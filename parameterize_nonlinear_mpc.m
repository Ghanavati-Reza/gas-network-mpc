%% parameterize_nonlinear_mpc.m
% Builds a nonlinear MPC using the Weymouth steady-state equation as the
% internal prediction model.  The Weymouth model is fitted to open-loop
% simulation data via nonlinear least squares.
%
% Prediction model structure (quasi-static, Hammerstein-like):
%   State:  x = [r_C1; r_C2; r_C3]   (compressor ratios — integrating states)
%   Input:  u = delta_r               (ratio increment per control step)
%   Output: y = f_weymouth(x)         (algebraic map: ratios -> pressures)
%
% The Weymouth map captures the nonlinear P^2 relationship between
% compressor discharge pressures and delivery node pressures.
%
% Saves:  nonlinear_mpc_model.mat
%   nlmpc_ctrl  — nlmpc object
%   weymouth    — struct with fitted Weymouth parameters
%   op          — nominal operating point
%   net         — network definition
%   Ts          — MPC sample time [s]

clear; clc;
net = network_definition();

Ts     = 300;            % MPC sample time [s]
step_dt = 3600;          % ratio step duration for steady-state sweep [s]
t_warm  = 6 * 3600;

r_nom = net.ratio_nom';
checkpoint = 'nonlinear_mpc_checkpoint.mat';

if isfile(checkpoint)
    fprintf('Loading sweep data from checkpoint...\n');
    load(checkpoint, 'r_sweep', 'P_ss_sweep');
    n_sweep = size(r_sweep, 1);
else
    %% ── 1. Steady-state sweep to fit Weymouth map ────────────────────────
    fprintf('Running steady-state sweep for Weymouth fitting...\n');
    rng(7);
    n_sweep = 200;

    r_sweep = [net.ratio_min(1) + (net.ratio_max(1)-net.ratio_min(1))*rand(n_sweep,1), ...
               net.ratio_min(2) + (net.ratio_max(2)-net.ratio_min(2))*rand(n_sweep,1), ...
               net.ratio_min(3) + (net.ratio_max(3)-net.ratio_min(3))*rand(n_sweep,1)];

    P_ss_sweep = zeros(n_sweep, 3);

    % Warm-up once at nominal
    t_wu = (0:step_dt:t_warm)';
    r_wu = repmat(r_nom, length(t_wu), 1);
    run_open_loop(net, t_wu, r_wu);

    for k = 1:n_sweep
        fprintf('  sweep point %d/%d  r=[%.3f %.3f %.3f]\n', k, n_sweep, r_sweep(k,:));
        t_ss = [0; step_dt*3];
        r_k  = repmat(r_sweep(k,:), 2, 1);
        [~, P_k] = run_open_loop(net, t_ss, r_k, true);
        P_ss_sweep(k,:) = P_k(end,:);
    end

    save(checkpoint, 'r_sweep', 'P_ss_sweep');
    fprintf('Checkpoint saved: %s\n', checkpoint);
end

%% ── 2. Fit Weymouth-inspired nonlinear map ───────────────────────────────
% For each delivery i, model:
%   P_del_i^2 = a_i0 + a_i1*r1^2 + a_i2*r2^2 + a_i3*r3^2
%              + a_i12*r1*r2 + a_i13*r1*r3 + a_i23*r2*r3
% (based on Weymouth's P_out^2 = P_in^2 - K*Q^2, where P_in comes from
%  compressor discharge P_in = r * P_suction, hence r^2 terms)
%
% Regression: Y = Phi * theta  where Y = P_del^2, Phi = regressor matrix

fprintf('Fitting Weymouth polynomial model...\n');
r1 = r_sweep(:,1);  r2 = r_sweep(:,2);  r3 = r_sweep(:,3);
Phi = [ones(n_sweep,1), r1.^2, r2.^2, r3.^2, r1.*r2, r1.*r3, r2.*r3];
n_feat = size(Phi, 2);   % 7

theta = zeros(n_feat, 3);
for o = 1:3
    Y_o = P_ss_sweep(:,o).^2;
    theta(:,o) = (Phi' * Phi) \ (Phi' * Y_o);
end

% Store Weymouth map
weymouth.theta = theta;
weymouth.feature_names = {'1','r1^2','r2^2','r3^2','r1*r2','r1*r3','r2*r3'};
weymouth.r_nom = r_nom;
weymouth.P_nom = arrayfun(@(o) sqrt(max(0, Phi(1,:)*theta(:,o))), 1:3);

% Validation RMSE
P_hat = zeros(n_sweep,3);
for o = 1:3
    P_hat(:,o) = sqrt(max(0, Phi * theta(:,o)));
end
rmse = sqrt(mean((P_hat - P_ss_sweep).^2));
fprintf('Weymouth fit RMSE: D2=%.1f Pa  D3=%.1f Pa  D4=%.1f Pa\n', rmse);

%% ── 3. Build nlmpc object ────────────────────────────────────────────────
fprintf('Building nonlinear MPC controller...\n');

% Dimensions
nx = 3;   % state  = [r1; r2; r3]
ny = 3;   % output = [P_D2; P_D3; P_D4]
nu = 3;   % input  = delta_r (ratio increments)

nlmpc_ctrl = nlmpc(nx, ny, nu);
nlmpc_ctrl.Ts = Ts;
nlmpc_ctrl.PredictionHorizon = 150;
nlmpc_ctrl.ControlHorizon    = 20;

% State transition: x(k+1) = x(k) + u(k)*Ts  (ratio integrates increments)
% Capture theta as a persistent/anonymous variable via a local function file.
% We write weymouth_state_fcn and weymouth_output_fcn as separate files below.
nlmpc_ctrl.Model.StateFcn  = 'weymouth_state_fcn';
nlmpc_ctrl.Model.OutputFcn = 'weymouth_output_fcn';

% Pass parameters (theta, Ts) to model functions
nlmpc_ctrl.Model.NumberOfParameters = 2;   % theta (7x3 mat) and Ts

% Input (MV) constraints — absolute ratio bounds (state = ratio directly)
for c = 1:3
    nlmpc_ctrl.MV(c).Min      = net.ratio_min(c);
    nlmpc_ctrl.MV(c).Max      = net.ratio_max(c);
    nlmpc_ctrl.MV(c).RateMin  = -net.ratio_rate * Ts;
    nlmpc_ctrl.MV(c).RateMax  =  net.ratio_rate * Ts;
end

% Output soft constraints
for o = 1:3
    nlmpc_ctrl.OV(o).Min = net.P_min;
end

% Cost: penalise going below P_min (asymmetric soft penalty via custom cost)
nlmpc_ctrl.Optimization.CustomCostFcn = 'weymouth_cost_fcn';
nlmpc_ctrl.Optimization.ReplaceStandardCost = false;

% Solver settings
nlmpc_ctrl.Optimization.SolverOptions.MaxIterations = 200;
nlmpc_ctrl.Optimization.SolverOptions.FunctionTolerance = 1e-6;

%% ── 4. Nominal operating point ───────────────────────────────────────────
x_nom = r_nom(:);
u_nom = zeros(3,1);
Phi_nom = [1, r_nom(1)^2, r_nom(2)^2, r_nom(3)^2, ...
           r_nom(1)*r_nom(2), r_nom(1)*r_nom(3), r_nom(2)*r_nom(3)];
y_nom = sqrt(max(0, Phi_nom * theta))';

op.x_nom = x_nom;
op.u_nom = u_nom;
op.y_nom = y_nom;
op.P_min = net.P_min;

%% ── 5. Write auxiliary function files ───────────────────────────────────
% These must exist as files on the MATLAB path for nlmpc to call them.
write_weymouth_fcns(theta, Ts, net.P_min, net.ratio_min, net.ratio_max);

% Validate nlmpc at nominal point
fprintf('Validating nlmpc at nominal operating point...\n');
validateFcns(nlmpc_ctrl, x_nom, u_nom, [], {theta, Ts});

%% ── 6. Save ──────────────────────────────────────────────────────────────
save('nonlinear_mpc_model.mat', 'nlmpc_ctrl', 'weymouth', 'op', 'net', 'Ts', ...
     'P_ss_sweep', 'r_sweep', 'theta', 'rmse');
fprintf('Saved: nonlinear_mpc_model.mat\n');
