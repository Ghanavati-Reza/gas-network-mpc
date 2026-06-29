%% parameterize_ml_mpc_v2.m
% Improved LSTM parameterization for ML-based MPC.
%
% Key improvements over v1:
%   - chunk_len=160 (matches prediction horizon of 150 steps)
%   - stride=10  → ~129 training chunks from same 120 h data
%   - Smaller network (48/24) without dropout — avoids memorisation
%   - mini_batch=64 for stable gradient estimates
%   - Fixed ValidationData format: {X_vl_cell, Y_vl_cell} (1×2 cell)
%
% Reuses ml_mpc_checkpoint.mat — no re-simulation needed.
% Saves: ml_mpc_model.mat  (overwrites previous)

clear; clc;
net_gas = network_definition();

Ts      = 300;
step_dt = 1800;
t_warm  = 6  * 3600;
t_train = 480 * 3600;
t_val   = 24  * 3600;

r_nom = net_gas.ratio_nom';
checkpoint = 'ml_mpc_checkpoint.mat';

%% ── 1. Load or generate simulation data ─────────────────────────────────
if isfile(checkpoint)
    fprintf('Loading simulation data from checkpoint...\n');
    load(checkpoint, 'U_train', 'Y_train', 'U_val', 'Y_val');
else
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
u_mean = mean(U_train);  u_std = std(U_train);
y_mean = mean(Y_train);  y_std = std(Y_train);

U_tr_n = (U_train - u_mean) ./ u_std;
Y_tr_n = (Y_train - y_mean) ./ y_std;
U_vl_n = (U_val   - u_mean) ./ u_std;
Y_vl_n = (Y_val   - y_mean) ./ y_std;

%% ── 3. Chunk into dense overlapping subsequences ─────────────────────────
% chunk_len=160 > prediction horizon (150) so LSTM sees the full control window.
% stride=10 gives ~129 chunks from 1440 training steps.
chunk_len = 160;
stride    = 10;

X_tr_cell = seq_chunks(U_tr_n', chunk_len, stride);
Y_tr_cell  = seq_chunks(Y_tr_n', chunk_len, stride);

% Validation: same chunking — fix: use {X,Y} 1×2 cell for ValidationData
X_vl_cell = seq_chunks(U_vl_n', chunk_len, stride);
Y_vl_cell  = seq_chunks(Y_vl_n', chunk_len, stride);

fprintf('  Training chunks  : %d  (length %d, stride %d)\n', numel(X_tr_cell), chunk_len, stride);
fprintf('  Validation chunks: %d\n', numel(X_vl_cell));

%% ── 4. Define LSTM network ───────────────────────────────────────────────
% Smaller capacity (48/24) without dropout — reduces overfitting on limited data.
% No dropout between LSTM layers: preserves hidden-state continuity.
nu_feat = 3;  ny_feat = 3;
hidden1 = 48;
hidden2 = 24;

layers = [
    sequenceInputLayer(nu_feat, 'Name', 'input')
    lstmLayer(hidden1, 'OutputMode', 'sequence', 'Name', 'lstm1')
    lstmLayer(hidden2, 'OutputMode', 'sequence', 'Name', 'lstm2')
    fullyConnectedLayer(ny_feat, 'Name', 'fc')
    regressionLayer('Name', 'output')
];

%% ── 5. Training options ──────────────────────────────────────────────────
mini_batch = 64;

opts_train = trainingOptions('adam', ...
    'MaxEpochs',            60, ...
    'MiniBatchSize',        mini_batch, ...
    'InitialLearnRate',     1e-3, ...
    'LearnRateSchedule',    'piecewise', ...
    'LearnRateDropFactor',  0.5, ...
    'LearnRateDropPeriod',  20, ...
    'GradientThreshold',    1, ...
    'ValidationData',       {X_vl_cell, Y_vl_cell}, ...   % correct 1×2 cell format
    'ValidationFrequency',  15, ...
    'Shuffle',              'every-epoch', ...
    'Plots',                'training-progress', ...
    'Verbose',              true);

%% ── 6. Train ─────────────────────────────────────────────────────────────
fprintf('Training LSTM on %d chunks...\n', numel(X_tr_cell));
[net_trained, train_info] = trainNetwork(X_tr_cell, Y_tr_cell, layers, opts_train);

%% ── 7. Evaluate on full continuous validation sequence ───────────────────
% Predict on the complete unbroken 24 h validation trajectory for a fair fit.
Y_pred_n = predict(net_trained, {U_vl_n'}, 'MiniBatchSize', 1);
Y_pred   = Y_pred_n{1}' .* y_std + y_mean;
val_fit  = zeros(1, 3);
fprintf('\nValidation fit on full sequence:\n');
for o = 1:3
    ss_tot     = sum((Y_val(:,o) - mean(Y_val(:,o))).^2);
    ss_res     = sum((Y_val(:,o) - Y_pred(:,o)).^2);
    val_fit(o) = 100*(1 - sqrt(ss_res/ss_tot));
    fprintf('  Output %d: %.1f%%\n', o, val_fit(o));
end

%% ── 8. MPC parameters ────────────────────────────────────────────────────
% In closed loop, the LSTM is used as a 1-step-ahead predictor with
% stateful hidden state initialised from recent ratio history.
% Optimisation horizon: Np=20 steps (100 min), Nc=5 moves.
ml_params.PredictionHorizon = 20;    % shorter than other MPCs for speed
ml_params.ControlHorizon    = 5;
ml_params.Ts                = Ts;
ml_params.u_mean            = u_mean;
ml_params.u_std             = u_std;
ml_params.y_mean            = y_mean;
ml_params.y_std             = y_std;
ml_params.W_y               = eye(3);
ml_params.w_soft            = 1e4;
ml_params.P_min             = net_gas.P_min;
ml_params.u_min             = net_gas.ratio_min(:)';
ml_params.u_max             = net_gas.ratio_max(:)';
ml_params.du_max            = net_gas.ratio_rate * Ts;
ml_params.hist_len          = chunk_len;   % LSTM warm-up history length

op.u_nom = r_nom;
op.y_nom = y_mean;

%% ── 9. Save ──────────────────────────────────────────────────────────────
save('ml_mpc_model.mat', 'net_trained', 'ml_params', 'op', 'net_gas', 'Ts', ...
     'train_info', 'layers', 'val_fit');
fprintf('Saved: ml_mpc_model.mat\n');

%% ── Local: chunk helper ──────────────────────────────────────────────────
function C = seq_chunks(X, chunk_len, stride)
[~, T] = size(X);
starts = 1 : stride : T - chunk_len + 1;
C = cell(1, numel(starts));
for k = 1:numel(starts)
    C{k} = X(:, starts(k) : starts(k)+chunk_len-1);
end
end

%% ── Local: generate sequence data ───────────────────────────────────────
function out = generate_sequence_data(net_gas, r_nom, t_warm, t_exp, step_dt, Ts, seed)
rng(seed * 37);
n_steps = floor(t_exp / step_dt);
r_exc = zeros(n_steps, 3);
for c = 1:3
    levels = linspace(net_gas.ratio_min(c), net_gas.ratio_max(c), 11);
    r_exc(:, c) = levels(randi(11, n_steps, 1));
end
for k = 2:n_steps
    max_jump = net_gas.ratio_rate * step_dt;
    for c = 1:3
        delta = r_exc(k,c) - r_exc(k-1,c);
        r_exc(k,c) = r_exc(k-1,c) + sign(delta)*min(abs(delta), max_jump);
    end
end
t_wu = (0:step_dt:t_warm)';
r_wu = repmat(r_nom, length(t_wu), 1);
run_open_loop(net_gas, t_wu, r_wu, true);
t_exc_steps = t_warm + (0:step_dt:(n_steps-1)*step_dt)';
[t_exc, P_exc, r_hist] = run_open_loop(net_gas, t_exc_steps, r_exc, true);
t_grid = (t_exc(1):Ts:t_exc(end))';
out.U  = interp1(t_exc, r_hist, t_grid, 'previous', 'extrap');
out.Y  = interp1(t_exc, P_exc,  t_grid);
out.t  = t_grid;
end
