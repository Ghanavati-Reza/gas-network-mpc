%% parameterize_ml_mpc.m
% Trains an LSTM network on open-loop simulation data to predict
% delivery pressures from a history of compressor ratio sequences.
% The trained network is used as the prediction model in a sampling MPC
% that evaluates candidate control trajectories via forward passes.
%
% Architecture:
%   Input  sequence: [r_C1(k), r_C2(k), r_C3(k)]  — 3 features
%   Output sequence: [P_D2(k), P_D3(k), P_D4(k)]  — 3 features
%   Network: sequenceInputLayer -> lstmLayer (2 stacked) -> fullyConnected
%   Training mode: sequence-to-sequence (one output per time step)
%
% Saves:  ml_mpc_model.mat
%   net_trained — trained dlnetwork / SeriesNetwork
%   ml_params   — struct: normalisation, horizons, MPC settings
%   op          — nominal operating point
%   net_gas     — gas network definition (renamed to avoid clash with DL 'net')
%   Ts          — MPC sample time [s]

clear; clc;
net_gas = network_definition();

Ts      = 300;
step_dt = 1800;         % shorter steps → richer input sequence
t_warm  = 6  * 3600;
t_train = 120 * 3600;   % 120 h training data (LSTM needs more data)
t_val   = 24  * 3600;   % 24 h validation

r_nom = net_gas.ratio_nom';

checkpoint = 'ml_mpc_checkpoint.mat';

if isfile(checkpoint)
    fprintf('Loading simulation data from checkpoint...\n');
    load(checkpoint, 'U_train', 'Y_train', 'U_val', 'Y_val');
else
    %% ── 1. Generate training data ────────────────────────────────────────
    fprintf('Generating training data (%d h)...\n', t_train/3600);
    rng(99);
    train_data = generate_sequence_data(net_gas, r_nom, t_warm, t_train, step_dt, Ts, 1);
    U_train = train_data.U;
    Y_train = train_data.Y;

    fprintf('Generating validation data (%d h)...\n', t_val/3600);
    rng(101);
    val_data = generate_sequence_data(net_gas, r_nom, t_warm, t_val, step_dt, Ts, 2);
    U_val = val_data.U;
    Y_val = val_data.Y;

    save(checkpoint, 'U_train', 'Y_train', 'U_val', 'Y_val');
    fprintf('Checkpoint saved: %s\n', checkpoint);
end

%% ── 2. Normalise ─────────────────────────────────────────────────────────
u_mean = mean(U_train); u_std = std(U_train);
y_mean = mean(Y_train); y_std = std(Y_train);

U_tr_n = (U_train - u_mean) ./ u_std;
Y_tr_n = (Y_train - y_mean) ./ y_std;
U_vl_n = (U_val   - u_mean) ./ u_std;
Y_vl_n = (Y_val   - y_mean) ./ y_std;

%% ── 3. Chunk into overlapping subsequences ───────────────────────────────
% Splitting the single long trajectory into many shorter chunks gives the
% LSTM diverse starting conditions and prevents memorisation of one sequence.
chunk_len = 500;    % steps per chunk (~42 min at Ts=300 s)
stride    = 100;    % overlap step — chunks start every 100 steps

X_tr_cell = seq_chunks(U_tr_n', chunk_len, stride);
Y_tr_cell  = seq_chunks(Y_tr_n', chunk_len, stride);

% Validation: use the full sequence (24 h = 288 steps, shorter than chunk_len)
X_vl_cell = {U_vl_n'};
Y_vl_cell  = {Y_vl_n'};

fprintf('  Training chunks  : %d  (length %d, stride %d)\n', ...
    numel(X_tr_cell), chunk_len, stride);
fprintf('  Validation chunks: %d\n', numel(X_vl_cell));

%% ── 4. Define LSTM network ───────────────────────────────────────────────
nu_feat = 3;   ny_feat = 3;
hidden1 = 128;   % larger capacity now that training data is chunked
hidden2 = 64;

layers = [
    sequenceInputLayer(nu_feat, 'Name', 'input')
    lstmLayer(hidden1, 'OutputMode', 'sequence', 'Name', 'lstm1')
    dropoutLayer(0.2, 'Name', 'drop1')
    lstmLayer(hidden2, 'OutputMode', 'sequence', 'Name', 'lstm2')
    dropoutLayer(0.2, 'Name', 'drop2')
    fullyConnectedLayer(ny_feat, 'Name', 'fc')
    regressionLayer('Name', 'output')
];

%% ── 5. Training options ──────────────────────────────────────────────────
mini_batch = min(32, numel(X_tr_cell));   % batch over chunks

opts_train = trainingOptions('adam', ...
    'MaxEpochs',            200, ...
    'MiniBatchSize',        mini_batch, ...
    'InitialLearnRate',     1e-3, ...
    'LearnRateSchedule',    'piecewise', ...
    'LearnRateDropFactor',  0.5, ...
    'LearnRateDropPeriod',  60, ...
    'GradientThreshold',    1, ...
    'ValidationData',       {X_vl_cell, Y_vl_cell}, ...
    'ValidationFrequency',  5, ...
    'Shuffle',              'every-epoch', ...   % shuffle chunks each epoch
    'Plots',                'training-progress', ...
    'Verbose',              true);

%% ── 6. Train ─────────────────────────────────────────────────────────────
fprintf('Training LSTM on %d chunks...\n', numel(X_tr_cell));
[net_trained, train_info] = trainNetwork(X_tr_cell, Y_tr_cell, layers, opts_train);

%% ── 7. Evaluate validation performance ──────────────────────────────────
% Predict on the full (single) validation sequence for a fair fit metric
Y_pred_n = predict(net_trained, {U_vl_n'}, 'MiniBatchSize', 1);
Y_pred   = Y_pred_n{1}' .* y_std + y_mean;
val_fit  = zeros(1, 3);
for o = 1:3
    ss_tot     = sum((Y_val(:,o) - mean(Y_val(:,o))).^2);
    ss_res     = sum((Y_val(:,o) - Y_pred(:,o)).^2);
    val_fit(o) = 100*(1 - sqrt(ss_res/ss_tot));
    fprintf('  Output %d validation fit: %.1f%%\n', o, val_fit(o));
end

%% ── 8. MPC parameters ────────────────────────────────────────────────────
ml_params.PredictionHorizon = 150;
ml_params.ControlHorizon    = 20;
ml_params.Ts                = Ts;
ml_params.u_mean            = u_mean;
ml_params.u_std             = u_std;
ml_params.y_mean            = y_mean;
ml_params.y_std             = y_std;
ml_params.W_y               = eye(3);
ml_params.w_soft            = 1e10;
ml_params.P_min             = net_gas.P_min;
ml_params.u_min             = net_gas.ratio_min(:)';
ml_params.u_max             = net_gas.ratio_max(:)';
ml_params.du_max            = net_gas.ratio_rate * Ts;

op.u_nom = r_nom;
op.y_nom = y_mean;

%% ── 9. Save ──────────────────────────────────────────────────────────────
save('ml_mpc_model.mat', 'net_trained', 'ml_params', 'op', 'net_gas', 'Ts', ...
     'train_info', 'layers', 'val_fit');
fprintf('Saved: ml_mpc_model.mat\n');


%% ── Local helper: chunk a [features x time] matrix into overlapping cells ──
function C = seq_chunks(X, chunk_len, stride)
% X: [features x T], returns cell array of [features x chunk_len] segments
[~, T] = size(X);
starts = 1 : stride : T - chunk_len + 1;
C = cell(1, numel(starts));
for k = 1:numel(starts)
    C{k} = X(:, starts(k) : starts(k)+chunk_len-1);
end
end

%% ── Local helper: generate sequence data ─────────────────────────────────
function out = generate_sequence_data(net_gas, r_nom, t_warm, t_exp, step_dt, Ts, seed)
rng(seed * 37);
n_steps = floor(t_exp / step_dt);

r_exc = zeros(n_steps, 3);
for c = 1:3
    levels = linspace(net_gas.ratio_min(c), net_gas.ratio_max(c), 11);
    r_exc(:, c) = levels(randi(11, n_steps, 1));
end
% Ramp-rate enforcement
for k = 2:n_steps
    max_jump = net_gas.ratio_rate * step_dt;
    for c = 1:3
        delta = r_exc(k,c) - r_exc(k-1,c);
        r_exc(k,c) = r_exc(k-1,c) + sign(delta)*min(abs(delta), max_jump);
    end
end

% Warm-up
t_wu = (0:step_dt:t_warm)';
r_wu = repmat(r_nom, length(t_wu), 1);
run_open_loop(net_gas, t_wu, r_wu, true);

t_exc_steps = t_warm + (0:step_dt:(n_steps-1)*step_dt)';
[t_exc, P_exc, r_hist] = run_open_loop(net_gas, t_exc_steps, r_exc, true);

% Uniform resample
t_grid = (t_exc(1):Ts:t_exc(end))';
out.U  = interp1(t_exc, r_hist, t_grid, 'previous', 'extrap');
out.Y  = interp1(t_exc, P_exc,  t_grid);
out.t  = t_grid;
end
