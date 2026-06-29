%% parameterize_ml_mpc_v3.m
% NARX-LSTM: input = [u(k), y(k-1)]  →  output = y(k)
% Feeding back past pressures as inputs gives the LSTM the output context
% needed to learn the closed-loop dynamics, not just the open-loop map.
%
% Reuses ml_mpc_checkpoint.mat — no re-simulation needed.
% Saves: ml_mpc_model.mat

clear; clc;
net_gas = network_definition();
Ts      = 300;
step_dt = 1800;
t_warm  = 6  * 3600;
t_train = 480 * 3600;
t_val   = 24  * 3600;
r_nom   = net_gas.ratio_nom';
checkpoint = 'ml_mpc_checkpoint.mat';

%% ── 1. Load data ─────────────────────────────────────────────────────────
if isfile(checkpoint)
    fprintf('Loading simulation data from checkpoint...\n');
    load(checkpoint, 'U_train', 'Y_train', 'U_val', 'Y_val');
else
    error('Checkpoint not found. Run parameterize_ml_mpc_v2.m first to generate it.');
end

%% ── 2. Normalise ─────────────────────────────────────────────────────────
u_mean = mean(U_train);  u_std = std(U_train);
y_mean = mean(Y_train);  y_std = std(Y_train);

U_tr_n = (U_train - u_mean) ./ u_std;
Y_tr_n = (Y_train - y_mean) ./ y_std;
U_vl_n = (U_val   - u_mean) ./ u_std;
Y_vl_n = (Y_val   - y_mean) ./ y_std;

%% ── 3. Build NARX feature matrix ─────────────────────────────────────────
% NARX sample k: input  = [u(k+1), y(k)]   (6 features)
%                output = y(k+1)            (3 targets)
% u(k+1) is the control action applied at step k+1; y(k) is the last
% measured pressure before that action takes effect.
% Inject 1% noise into training feedback — forces the LSTM to recover from
% imperfect pressure readings, hardening it against error drift in rollouts.
noise_level   = 0.01;
Y_tr_feedback = Y_tr_n(1:end-1, :) + randn(size(Y_tr_n(1:end-1, :))) * noise_level;

X_tr_narx = [U_tr_n(2:end, :), Y_tr_feedback];         % [N-1 × 6]
Y_tr_narx = Y_tr_n(2:end, :);                           % [N-1 × 3]

% Validation feedback stays clean — honest evaluation, no noise
X_vl_narx = [U_vl_n(2:end, :), Y_vl_n(1:end-1, :)];
Y_vl_narx = Y_vl_n(2:end, :);

%% ── 4. Chunk into overlapping subsequences ───────────────────────────────
chunk_len = 160;
stride    = 10;

X_tr_cell = seq_chunks(X_tr_narx', chunk_len, stride);
Y_tr_cell  = seq_chunks(Y_tr_narx', chunk_len, stride);
X_vl_cell  = seq_chunks(X_vl_narx', chunk_len, stride);
Y_vl_cell  = seq_chunks(Y_vl_narx', chunk_len, stride);

fprintf('  NARX training chunks  : %d  (length %d, stride %d)\n', ...
    numel(X_tr_cell), chunk_len, stride);
fprintf('  NARX validation chunks: %d\n', numel(X_vl_cell));

%% ── 5. Network architecture ──────────────────────────────────────────────
nu_feat = 6;   % 3 compressor ratios + 3 feedback pressures
ny_feat = 3;
hidden1 = 48;
hidden2 = 24;

layers = [
    sequenceInputLayer(nu_feat, 'Name', 'input')
    lstmLayer(hidden1, 'OutputMode', 'sequence', 'Name', 'lstm1')
    lstmLayer(hidden2, 'OutputMode', 'sequence', 'Name', 'lstm2')
    fullyConnectedLayer(ny_feat, 'Name', 'fc')
    regressionLayer('Name', 'output')
];

%% ── 6. Training options ──────────────────────────────────────────────────
opts_train = trainingOptions('adam', ...
    'MaxEpochs',            40, ...
    'MiniBatchSize',        64, ...
    'InitialLearnRate',     1e-3, ...
    'LearnRateSchedule',    'piecewise', ...
    'LearnRateDropFactor',  0.5, ...
    'LearnRateDropPeriod',  15, ...
    'GradientThreshold',    1, ...
    'ValidationData',       {X_vl_cell, Y_vl_cell}, ...
    'ValidationFrequency',  15, ...
    'Shuffle',              'every-epoch', ...
    'Plots',                'training-progress', ...
    'Verbose',              true);

%% ── 7. Train ─────────────────────────────────────────────────────────────
fprintf('Training NARX-LSTM on %d chunks...\n', numel(X_tr_cell));
[net_trained, train_info] = trainNetwork(X_tr_cell, Y_tr_cell, layers, opts_train);

%% ── 8. Closed-loop rollout validation ────────────────────────────────────
% Feed predictions back as the next step's pressure input (mimics closed-loop use).
% This is more honest than free-run predict() because it matches the MPC usage pattern.
N_vl = size(X_vl_narx, 1);
Y_pred_n = zeros(N_vl, ny_feat);

net_eval      = resetState(net_trained);   % clean state — no warm-up
y_feedback_n  = Y_vl_n(1, :);             % y(0): actual first measurement

fprintf('\nRunning closed-loop rollout on validation sequence (%d steps)...\n', N_vl);
for k = 1:N_vl
    u_k_n = U_vl_n(k+1, :);                          % u(k+1) normalized
    x_k   = [u_k_n, y_feedback_n]';                  % [6×1] NARX input
    [net_eval, y_k_cell] = predictAndUpdateState(net_eval, {x_k}, 'MiniBatchSize', 1);
    y_k_n = y_k_cell{1}(:, end)';                    % [1×3] predicted (normalized)
    Y_pred_n(k, :) = y_k_n;
    y_feedback_n   = y_k_n;                           % feed prediction back
end

Y_pred       = Y_pred_n .* y_std + y_mean;
Y_vl_compare = Y_val(2:end, :);   % ground truth aligned with predictions

fprintf('\n--- NARX-LSTM Rollout Validation Fit ---\n');
val_fit = zeros(1, 3);
for o = 1:3
    ss_tot     = sum((Y_vl_compare(:,o) - mean(Y_vl_compare(:,o))).^2);
    ss_res     = sum((Y_vl_compare(:,o) - Y_pred(:,o)).^2);
    val_fit(o) = 100 * (1 - sqrt(ss_res / ss_tot));
    fprintf('  Output %d: %.1f%%\n', o, val_fit(o));
end

%% ── 9. MPC parameters ────────────────────────────────────────────────────
ml_params.PredictionHorizon = 20;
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
ml_params.hist_len          = chunk_len;   % LSTM warm-up history in closed loop
ml_params.narx              = true;        % flag: closed loop uses NARX feedback

op.u_nom = r_nom;
op.y_nom = y_mean;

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
