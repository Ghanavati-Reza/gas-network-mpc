%% parameterize_volterra_mpc.m
% Identifies a 2nd-order discrete Volterra series model from excitation data,
% then builds a custom MPC that exploits its quadratic-in-u prediction
% structure (the optimisation remains a QP).
%
% Volterra model (MISO per output channel, truncated to order 2):
%   y_o(k) = y0_o
%          + sum_{i=1}^{p} H1_o(i,:) * u(k-i)
%          + sum_{i=1}^{p} sum_{j=i}^{p} u(k-i)' * H2_o(:,:,i,j) * u(k-j)
%
%   u in R^3 (ratio increments from nominal), y_o in R (pressure deviation)
%   p = memory length (number of past steps retained)
%
% Saves:  volterra_mpc_model.mat
%   volterra    — struct with H1, H2, memory p, operating point
%   mpc_params  — struct: horizons, constraints, weights for the MPC loop
%   net         — network definition
%   Ts          — MPC sample time [s]

clear; clc;
net = network_definition();

Ts      = 300;
step_dt = 3600;
t_warm  = 6 * 3600;
t_exp   = 60 * 3600;     % longer experiment for Volterra (more parameters)
p_mem   = 15;             % Volterra memory length [steps] — covers ~75 min

r_nom = net.ratio_nom';

checkpoint = 'volterra_mpc_checkpoint.mat';

if isfile(checkpoint)
    fprintf('Loading excitation data from checkpoint...\n');
    load(checkpoint, 't_exc', 'P_exc', 'r_hist');
else
    %% ── 1. Generate rich excitation data ─────────────────────────────────
    fprintf('Running warm-up...\n');
    t_wu = (0:step_dt:t_warm)';
    r_wu = repmat(r_nom, length(t_wu), 1);
    run_open_loop(net, t_wu, r_wu);

    fprintf('Running Volterra excitation (multi-sine + random steps)...\n');
    rng(13);
    n_steps_exc = floor(t_exp / step_dt);

    r_exc = zeros(n_steps_exc, 3);
    for c = 1:3
        levels = linspace(net.ratio_min(c), net.ratio_max(c), 9);
        r_exc(:, c) = levels(randi(9, n_steps_exc, 1));
    end
    for k = 2:n_steps_exc
        max_jump = net.ratio_rate * step_dt;
        for c = 1:3
            delta = r_exc(k,c) - r_exc(k-1,c);
            r_exc(k,c) = r_exc(k-1,c) + sign(delta)*min(abs(delta), max_jump);
        end
    end

    t_exc_steps = t_warm + (0:step_dt:(n_steps_exc-1)*step_dt)';
    [t_exc, P_exc, r_hist] = run_open_loop(net, t_exc_steps, r_exc, true);

    save(checkpoint, 't_exc', 'P_exc', 'r_hist');
    fprintf('Checkpoint saved: %s\n', checkpoint);
end

%% ── 2. Resample to uniform Ts grid ──────────────────────────────────────
t_grid = (t_exc(1) : Ts : t_exc(end))';
Y = interp1(t_exc, P_exc,  t_grid);
U = interp1(t_exc, r_hist, t_grid, 'previous', 'extrap');

% Operating point = mean of first 5 samples
y_op = mean(Y(1:5,:), 1);
u_op = r_nom;
Y_inc = Y - y_op;
U_inc = U - u_op;   % [n_t x 3] ratio increments

%% ── 3. Build Volterra regressor matrix and identify kernels ──────────────
fprintf('Building Volterra regressors...\n');
nu = 3;   ny = 3;
n_t = size(U_inc, 1);

% Number of 1st-order terms: p*nu = 15*3 = 45
% Number of 2nd-order terms: p*(p+1)/2 * nu^2 = 120 * 9 = 1080  (with symmetry)
% Total per output: 1 + 45 + 1080 = 1126

n1 = p_mem * nu;
n2 = (p_mem*(p_mem+1)/2) * nu * nu;   % upper-triangle pairs
n_phi = 1 + n1 + n2;

fprintf('  Regressor size: %d x %d  (outputs: %d)\n', n_t - p_mem, n_phi, ny);

Phi = zeros(n_t - p_mem, n_phi);
for k = p_mem+1 : n_t
    row = k - p_mem;
    col = 1;
    Phi(row, col) = 1;   col = col + 1;

    % 1st-order terms
    for i = 1:p_mem
        Phi(row, col:col+nu-1) = U_inc(k-i, :);
        col = col + nu;
    end

    % 2nd-order terms (upper triangle, i<=j)
    for i = 1:p_mem
        for j = i:p_mem
            for a = 1:nu
                for b = 1:nu
                    Phi(row, col) = U_inc(k-i,a) * U_inc(k-j,b);
                    col = col + 1;
                end
            end
        end
    end
end
Y_reg = Y_inc(p_mem+1:end, :);

% Ridge regression (regularised LS) to handle large kernel dimension
fprintf('Identifying kernels via ridge regression...\n');
lambda = 1e-3 * trace(Phi'*Phi) / n_phi;   % auto-scale regularisation
Theta = (Phi'*Phi + lambda*eye(n_phi)) \ (Phi'*Y_reg);   % [n_phi x ny]

% Validation fit
Y_hat = Phi * Theta;
for o = 1:ny
    ss_tot  = sum((Y_reg(:,o) - mean(Y_reg(:,o))).^2);
    ss_res  = sum((Y_reg(:,o) - Y_hat(:,o)).^2);
    fit_pct = 100*(1 - sqrt(ss_res/ss_tot));
    fprintf('  Output %d fit: %.1f%%\n', o, fit_pct);
end

%% ── 4. Unpack kernels into H1 and H2 structs ────────────────────────────
% H1{o}(i,a)     — 1st-order kernel: lag i, input a, output o
% H2{o}(a,b,i,j) — 2nd-order kernel: inputs a,b, lags i,j, output o
H1 = cell(ny,1);
H2 = cell(ny,1);
for o = 1:ny
    theta_o = Theta(:, o);
    H1{o} = zeros(p_mem, nu);
    H2{o} = zeros(nu, nu, p_mem, p_mem);

    col = 2;   % skip bias term
    for i = 1:p_mem
        H1{o}(i,:) = theta_o(col:col+nu-1)';
        col = col + nu;
    end
    for i = 1:p_mem
        for j = i:p_mem
            for a = 1:nu
                for b = 1:nu
                    H2{o}(a,b,i,j) = theta_o(col);
                    H2{o}(b,a,j,i) = theta_o(col);  % symmetry
                    col = col + 1;
                end
            end
        end
    end
end
bias = Theta(1,:);   % constant offsets

%% ── 5. Pack model and MPC parameters ────────────────────────────────────
volterra.H1    = H1;
volterra.H2    = H2;
volterra.bias  = bias;
volterra.p_mem = p_mem;
volterra.nu    = nu;
volterra.ny    = ny;
volterra.Ts    = Ts;
volterra.u_op  = u_op;
volterra.y_op  = y_op;

% MPC solver parameters for use in the control loop
mpc_params.PredictionHorizon = 150;
mpc_params.ControlHorizon    = 20;
mpc_params.W_y    = eye(ny);                  % output penalty weight
mpc_params.W_u    = 0.01 * eye(nu);           % MV rate penalty
mpc_params.w_soft = 1e10;                     % soft constraint violation penalty
mpc_params.P_min  = net.P_min;
mpc_params.u_min  = net.ratio_min(:)';
mpc_params.u_max  = net.ratio_max(:)';
mpc_params.du_max = net.ratio_rate * Ts;
mpc_params.Ts     = Ts;

op.u_nom = u_op;
op.y_nom = y_op;

%% ── 6. Write Volterra prediction helper ─────────────────────────────────
% volterra_predict.m — evaluates the model given current U history
fid = fopen('volterra_predict.m','w');
fprintf(fid, ['function y_pred = volterra_predict(U_hist, volterra)\n',...
    '%% U_hist: [p_mem x nu] most recent control inputs (latest last)\n',...
    'p = volterra.p_mem; nu = volterra.nu; ny = volterra.ny;\n',...
    'y_pred = volterra.bias(:);\n',...
    'for o = 1:ny\n',...
    '  for i = 1:p\n',...
    '    y_pred(o) = y_pred(o) + volterra.H1{o}(i,:) * U_hist(p+1-i,:)'';\n',...
    '  end\n',...
    '  for i = 1:p\n',...
    '    for j = i:p\n',...
    '      y_pred(o) = y_pred(o) + U_hist(p+1-i,:) * squeeze(volterra.H2{o}(:,:,i,j)) * U_hist(p+1-j,:)'';\n',...
    '    end\n',...
    '  end\n',...
    'end\n',...
    'end\n']);
fclose(fid);
fprintf('Wrote: volterra_predict.m\n');

%% ── 7. Save ──────────────────────────────────────────────────────────────
save('volterra_mpc_model.mat', 'volterra', 'mpc_params', 'op', 'net', 'Ts', ...
     'Phi', 'Theta', 'Y_reg', 'Y_hat');
fprintf('Saved: volterra_mpc_model.mat\n');
