%% retrain_ml_mpc.m
% Continues LSTM training from the saved network weights.
% Skips the expensive simulation — loads data from ml_mpc_checkpoint.mat
% and the trained network from ml_mpc_model.mat.
%
% Edit n_extra_epochs below to control how many more epochs to add.

%clear; clc;
net_gas = network_definition();

n_extra_epochs = 300;   % ← adjust as needed
Ts = 300;

%% ── Load checkpoint data ─────────────────────────────────────────────────
fprintf('Loading simulation data from checkpoint...\n');
load('ml_mpc_checkpoint.mat', 'U_train', 'Y_train', 'U_val', 'Y_val');

%% ── Load previous trained network ────────────────────────────────────────
fprintf('Loading previously trained network...\n');
prev = load('ml_mpc_model.mat', 'net_trained', 'ml_params');
net_prev = prev.net_trained;
ml_params = prev.ml_params;

% Re-use the same normalisation so the network weights are still valid
u_mean = ml_params.u_mean;  u_std = ml_params.u_std;
y_mean = ml_params.y_mean;  y_std = ml_params.y_std;

%% ── Normalise ────────────────────────────────────────────────────────────
U_tr_n = (U_train - u_mean) ./ u_std;
Y_tr_n = (Y_train - y_mean) ./ y_std;
U_vl_n = (U_val   - u_mean) ./ u_std;
Y_vl_n = (Y_val   - y_mean) ./ y_std;

X_tr_cell = {U_tr_n'};
Y_tr_cell  = {Y_tr_n'};
X_vl_cell  = {U_vl_n'};
Y_vl_cell  = {Y_vl_n'};

%% ── Training options (continued training, lower LR) ─────────────────────
opts_retrain = trainingOptions('adam', ...
    'MaxEpochs',            n_extra_epochs, ...
    'MiniBatchSize',        1, ...
    'InitialLearnRate',     1e-4, ...        % lower LR for fine-tuning
    'LearnRateSchedule',    'piecewise', ...
    'LearnRateDropFactor',  0.5, ...
    'LearnRateDropPeriod',  100, ...
    'GradientThreshold',    1, ...
    'ValidationData',       {X_vl_cell, Y_vl_cell}, ...
    'ValidationFrequency',  5, ...
    'Shuffle',              'never', ...
    'Plots',                'training-progress', ...
    'Verbose',              true);

%% ── Continue training from existing weights ──────────────────────────────
fprintf('Continuing training for %d more epochs...\n', n_extra_epochs);
[net_trained, train_info] = trainNetwork(X_tr_cell, Y_tr_cell, ...
    net_prev.Layers, opts_retrain);

%% ── Evaluate ─────────────────────────────────────────────────────────────
fprintf('\nValidation fit after retraining:\n');
Y_pred_n = predict(net_trained, X_vl_cell, 'MiniBatchSize', 1);
Y_pred   = Y_pred_n{1}' .* y_std + y_mean;
val_fit  = zeros(1, 3);
for o = 1:3
    ss_tot     = sum((Y_val(:,o) - mean(Y_val(:,o))).^2);
    ss_res     = sum((Y_val(:,o) - Y_pred(:,o)).^2);
    val_fit(o) = 100*(1 - sqrt(ss_res/ss_tot));
    fprintf('  Output %d: %.1f%%\n', o, val_fit(o));
end

%% ── Save (overwrites ml_mpc_model.mat) ──────────────────────────────────
layers = net_trained.Layers;
save('ml_mpc_model.mat', 'net_trained', 'ml_params', 'op', 'net_gas', 'Ts', ...
     'train_info', 'layers', 'val_fit');
fprintf('Saved: ml_mpc_model.mat  (retrained, %d total epochs requested)\n', ...
    100 + n_extra_epochs);
