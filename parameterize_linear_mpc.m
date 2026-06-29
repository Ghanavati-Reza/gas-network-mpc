%% parameterize_linear_mpc.m
% Identifies a linear state-space model (via n4sid) from open-loop
% multi-level random-step excitation, then builds an MPC controller.
%
% Inputs  (u): compressor ratios  [r_C1, r_C2, r_C3]          (3 inputs)
% Outputs (y): delivery pressures [P_D2, P_D3, P_D4]  [Pa]   (3 outputs)
%
% Saves:  linear_mpc_model.mat
%   mpc_ctrl    — mpc object (ready for sim / deployment)
%   sys_id      — identified idss model
%   op          — nominal operating point struct
%   net         — network definition
%   Ts          — MPC sample time [s]

%clear; clc;
net = network_definition();

%% ── 1. Simulation settings ───────────────────────────────────────────────
Ts      = 300;                      % MPC sample time [s]
t_warm  = 6 * 3600;                 % warm-up to reach steady state [s]
t_exp   = 48 * 3600;                % excitation duration [s]
step_dt = 3600;                     % ratio held constant for this long [s]
r_nom   = net.ratio_nom';           % [1 x 3]

checkpoint = 'linear_mpc_checkpoint.mat';

if isfile(checkpoint)
    %% ── Load checkpoint (skip simulation) ───────────────────────────────
    fprintf('Loading excitation data from checkpoint...\n');
    load(checkpoint, 't_exc', 'P_exc', 'r_hist', 'P_ss');
    fprintf('Steady-state delivery pressures: D2=%.2f MPa  D3=%.2f MPa  D4=%.2f MPa\n', ...
        P_ss / 1e6);
else
    %% ── 2. Warm-up run ───────────────────────────────────────────────────
    fprintf('Running warm-up simulation...\n');
    t_warm_steps = (0 : step_dt : t_warm)';
    r_warm = repmat(r_nom, length(t_warm_steps), 1);
    [~, P_w] = run_open_loop(net, t_warm_steps, r_warm);
    P_ss = P_w(end, :);
    fprintf('Steady-state delivery pressures: D2=%.2f MPa  D3=%.2f MPa  D4=%.2f MPa\n', ...
        P_ss / 1e6);

    %% ── 3. Multi-level random-step excitation ────────────────────────────
    fprintf('Running excitation simulation...\n');
    rng(42);
    n_steps_exc = floor(t_exp / step_dt);

    r_exc = zeros(n_steps_exc, 3);
    for c = 1:3
        levels = linspace(net.ratio_min(c), net.ratio_max(c), 7);
        r_exc(:, c) = levels(randi(7, n_steps_exc, 1));
    end
    for k = 2:n_steps_exc
        max_jump = net.ratio_rate * step_dt;
        for c = 1:3
            r_exc(k,c) = r_exc(k-1,c) + ...
                sign(r_exc(k,c)-r_exc(k-1,c)) * min(abs(r_exc(k,c)-r_exc(k-1,c)), max_jump);
        end
    end

    t_exc_steps = t_warm + (0:step_dt:(n_steps_exc-1)*step_dt)';
    [t_exc, P_exc, r_hist] = run_open_loop(net, t_exc_steps, r_exc, true);

    %% ── Save checkpoint ──────────────────────────────────────────────────
    save(checkpoint, 't_exc', 'P_exc', 'r_hist', 'P_ss');
    fprintf('Checkpoint saved: %s\n', checkpoint);
end

%% ── 4. Resample to uniform Ts grid (required for n4sid) ──────────────────
t_grid = (t_exc(1) : Ts : t_exc(end))';

% Delivery pressures (output) — interpolate
Y_raw = interp1(t_exc, P_exc, t_grid);

% Compressor ratios (input) — ZOH resample
U_raw = interp1(t_exc, r_hist, t_grid, 'previous', 'extrap');

% Remove mean (identify incremental model around operating point)
y_op = mean(Y_raw(1:10, :), 1);    % use first few samples ≈ SS from warm-up
u_op = r_nom;                       % nominal ratios

Y_inc = Y_raw - y_op;
U_inc = U_raw - u_op;

%% ── 5. System identification with n4sid ─────────────────────────────────
fprintf('Identifying state-space model...\n');
data = iddata(Y_inc, U_inc, Ts, ...
    'InputName',  {'r_C1','r_C2','r_C3'}, ...
    'OutputName', {'P_D2','P_D3','P_D4'}, ...
    'InputUnit',  {'-','-','-'}, ...
    'OutputUnit', {'Pa','Pa','Pa'});

% Split: first 70% identification, last 30% validation
n_id  = floor(0.7 * length(t_grid));
data_id  = data(1:n_id);
data_val = data(n_id+1:end);

% Identify — try orders 4..12, pick best by AIC
opt = n4sidOptions('Focus','simulation','Display','off');
orders = 4:2:12;
fit_pct = zeros(size(orders));
sys_candidates = cell(size(orders));
for k = 1:length(orders)
    sys_candidates{k} = n4sid(data_id, orders(k), opt);
    [~, fit_vec] = compare(data_val, sys_candidates{k});
    fit_pct(k) = mean(fit_vec);   % average fit % across all 3 outputs
end
[~, best] = max(fit_pct);
sys_id = sys_candidates{best};
fprintf('Best model order: %d  (avg validation fit: %.1f%%)\n', orders(best), fit_pct(best));

%% ── 6. Build MPC controller ─────────────────────────────────────────────
fprintf('Building MPC controller...\n');
% Convert idss to standard ss before passing to mpc()
sys_ss = ss(sys_id);
% Pass horizons directly to constructor (150 steps * 300 s = 12.5 h prediction)
mpc_ctrl = mpc(sys_ss, Ts, 150, 20);

% Input (MV) constraints: ratio bounds and ramp rate
for c = 1:3
    mpc_ctrl.MV(c).Min      = net.ratio_min(c) - u_op(c);   % incremental
    mpc_ctrl.MV(c).Max      = net.ratio_max(c) - u_op(c);
    mpc_ctrl.MV(c).RateMin  = -net.ratio_rate * Ts;
    mpc_ctrl.MV(c).RateMax  =  net.ratio_rate * Ts;
    mpc_ctrl.MV(c).ScaleFactor = 0.1;
end

% Output (OV) soft constraint: pressure must stay above P_min
% Penalty approach — large weight on going below setpoint
P_min_inc = net.P_min - y_op;       % incremental P_min
for o = 1:3
    mpc_ctrl.OV(o).Min         = P_min_inc(o);
    mpc_ctrl.OV(o).MinECR      = 1;         % soft (ECR=1 → softened)
    mpc_ctrl.OV(o).ScaleFactor = 1e6;       % scale to ~1 (pressures in Pa)
end

% Weights
mpc_ctrl.Weights.OutputVariables        = [1, 1, 1];
mpc_ctrl.Weights.ManipulatedVariables   = [0, 0, 0];
mpc_ctrl.Weights.ManipulatedVariablesRate = [0.5, 0.5, 0.5];

%% ── 7. Operating point struct ────────────────────────────────────────────
op.u_nom   = u_op;     % nominal compressor ratios
op.y_nom   = y_op;     % nominal delivery pressures [Pa]
op.P_min   = net.P_min;

%% ── 8. Validate and save ─────────────────────────────────────────────────
fprintf('Validating MPC object...\n');
review(mpc_ctrl);

save('linear_mpc_model.mat', 'mpc_ctrl', 'sys_id', 'op', 'net', 'Ts', ...
     'data_id', 'data_val', 'fit_pct', 'orders');
fprintf('Saved: linear_mpc_model.mat\n');
