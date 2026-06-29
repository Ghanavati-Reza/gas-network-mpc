function [t_out, P_out, r_out] = run_closed_loop(net, n_dist, x0, ctrl_type, ...
    Ts, n_steps, P_ref, del_idx, models)
% RUN_CLOSED_LOOP  Simulate the disturbed gas network under one controller.
%
% Inputs
%   net        — original network_definition() struct
%   n_dist     — node matrix with supply pressures already dropped (disturbance)
%   x0         — initial state vector (end of warm-up)
%   ctrl_type  — 'PID' | 'Linear MPC' | 'Nonlinear MPC' | 'Volterra MPC' | 'ML MPC'
%   Ts         — control sample time [s]
%   n_steps    — number of control steps to simulate
%   P_ref      — [1x3] delivery pressure setpoints [Pa]
%   del_idx    — [1x3] state indices for delivery pressures
%   models     — struct with fields: lin, nl, vol, ml (loaded .mat structs)

p_net = net.p;
N     = net.N;
dx    = net.dx;
sg    = net.sg;
d     = net.d;
F     = net.F;
T     = net.T;

opts = odeset('RelTol',1e-4,'AbsTol',1e-6,'MaxStep',300);

t_out = zeros(n_steps, 1);
P_out = zeros(n_steps, 3);
r_out = zeros(n_steps, 3);

r_cur  = net.ratio_nom(:)';    % [1x3] current ratios — must stay row vector
x_cur  = x0;
dr_max = net.ratio_rate * Ts;

%% ── Controller-specific initialisation ──────────────────────────────────
switch ctrl_type

    case 'PID'
        e_int = zeros(3,1);
        % Gains tuned for gas network (slow dynamics, ~MPa scale)
        Kp = 8e-8;    % ratio / Pa
        Ki = 4e-11;   % ratio / (Pa·s)
        % Pairing: C1→D2, C2→D3, C3→D4 (nearest compressor to each industrial delivery)
        pid_pair = [1 2 3];   % output index for each compressor

    case 'Linear MPC'
        mpc_ctrl  = models.lin.mpc_ctrl;
        y_op      = models.lin.op.y_nom(:)';   % [1x3]
        u_op      = models.lin.op.u_nom(:)';   % [1x3]
        mpc_state = mpcstate(mpc_ctrl);
        y_ref_inc = P_ref - y_op;

    case 'Nonlinear MPC'
        theta  = models.nl.weymouth.theta;   % [7x3]
        r_min  = net.ratio_min(:);
        r_max  = net.ratio_max(:);
        fmin_opts = optimoptions('fmincon','Display','off', ...
            'MaxIterations',200,'OptimalityTolerance',1e-6);
        r_cur_nl = r_cur(:);   % [3x1] tracked separately for Weymouth solver

    case 'ML MPC'
        lstm_net  = models.ml.net_trained;
        ml_p      = models.ml.ml_params;
        u_mean_ml = ml_p.u_mean(:)';
        u_std_ml  = ml_p.u_std(:)';
        y_mean_ml = ml_p.y_mean(:)';
        y_std_ml  = ml_p.y_std(:)';
        hist_len  = ml_p.hist_len;
        Np_ml     = ml_p.PredictionHorizon;
        Nc_ml     = ml_p.ControlHorizon;
        narx_mode = isfield(ml_p, 'narx') && ml_p.narx;
        % Sliding history windows: [hist_len x 3] oldest first
        U_hist_ml = repmat(r_cur, hist_len, 1);
        Y_hist_ml = repmat(y_mean_ml, hist_len, 1);   % init with nominal pressures
        r_cur_ml  = r_cur(:);
        fmin_opts_ml = optimoptions('fmincon','Display','off', ...
            'MaxIterations', 150, 'OptimalityTolerance', 1e-5);

    case 'Volterra MPC'
        v      = models.vol.volterra;
        p_mem  = v.p_mem;
        u_op   = v.u_op(:)';   % [1x3]
        y_op   = v.y_op(:)';   % [1x3]
        % U_hist: [p_mem x 3] most recent inputs (oldest first)
        U_hist = repmat(u_op, p_mem, 1);
        Np_vol = 30;    % reduced horizon for tractability
        Nc_vol = 10;
        fmin_opts = optimoptions('fmincon','Display','off', ...
            'MaxIterations',300,'OptimalityTolerance',1e-6);
end

%% ── Control loop ─────────────────────────────────────────────────────────
for k = 1:n_steps
    t_k = (k-1) * Ts;

    % Measure delivery pressures
    P_del = x_cur(del_idx)';   % [1x3]

    %% Compute control action
    switch ctrl_type

        %% ── PID ──────────────────────────────────────────────────────────
        case 'PID'
            e = (P_ref - P_del)';   % [3x1] error
            e_int = e_int + e * Ts;
            % Anti-windup: clamp integrator so ratio stays in bounds
            e_int = max(-0.5/Ki, min(0.5/Ki, e_int));
            delta_r = Kp * e(pid_pair) + Ki * e_int(pid_pair);  % [3x1]
            r_new = r_cur + delta_r';                             % [1x3]
            r_new = max(net.ratio_min(:)', min(net.ratio_max(:)', r_new));
            % Ramp rate
            dr = r_new - r_cur;
            r_cur = r_cur + sign(dr) .* min(abs(dr), dr_max);

        %% ── Linear MPC ───────────────────────────────────────────────────
        case 'Linear MPC'
            y_meas = P_del - y_op;   % [1x3] incremental measurement
            [mv, ~] = mpcmove(mpc_ctrl, mpc_state, y_meas', y_ref_inc');
            r_new = mv(:)' + u_op;                                   % [1x3]
            r_new = max(net.ratio_min(:)', min(net.ratio_max(:)', r_new));
            dr = r_new - r_cur;
            r_cur = r_cur + sign(dr) .* min(abs(dr), dr_max);

        %% ── Nonlinear MPC (Weymouth static optimisation + bias correction) ──
        case 'Nonlinear MPC'
            % Output bias: difference between measurement and model prediction
            % at the current ratio — acts as a step-disturbance estimate so
            % the static Weymouth map can reject supply-pressure disturbances.
            r1=r_cur_nl(1); r2=r_cur_nl(2); r3=r_cur_nl(3);
            phi_cur = [1, r1^2, r2^2, r3^2, r1*r2, r1*r3, r2*r3];
            P_model = sqrt(max(zeros(1,3), phi_cur * theta))';   % [3x1]
            bias_nl = P_del(:) - P_model;                        % [3x1]

            lb = max(r_min, r_cur_nl - dr_max);
            ub = min(r_max, r_cur_nl + dr_max);
            cost_nl = @(r) weymouth_cost_biased(r, P_ref(:), theta, net.P_min, bias_nl);
            [r_opt, ~] = fmincon(cost_nl, r_cur_nl, [], [], [], [], lb, ub, [], fmin_opts);
            r_cur_nl = r_opt(:);
            r_cur    = r_opt(:)';

        %% ── ML MPC (NARX-LSTM + output-bias correction + fmincon) ──────
        case 'ML MPC'
            if narx_mode
                % NARX warm-up: feed [u(k+1), y(k)] pairs from history
                % XY_warm(j) = [U_hist(j+1), Y_hist(j)], j=1..hist_len-1
                XY_warm_n = [ ...
                    (U_hist_ml(2:end,:) - u_mean_ml) ./ u_std_ml, ...
                    (Y_hist_ml(1:end-1,:) - y_mean_ml) ./ y_std_ml ];  % [(hist-1)×6]
                net_state_ml = resetState(lstm_net);
                [net_state_ml, ~] = predictAndUpdateState(net_state_ml, ...
                    {XY_warm_n'}, 'MiniBatchSize', 1);
                % Current-step NARX input: [r_cur, Y_hist(end)] = [u(k), y(k-1)]
                y_last_n   = (Y_hist_ml(end,:) - y_mean_ml) ./ y_std_ml;  % [1×3]
                u_cur_n    = (r_cur - u_mean_ml) ./ u_std_ml;
                x_narx_cur = [u_cur_n, y_last_n]';                         % [6×1]
                [net_state_ml, y_cur_cell] = predictAndUpdateState( ...
                    net_state_ml, {x_narx_cur}, 'MiniBatchSize', 1);
                y_cur_n = double(y_cur_cell{1}(:,end)');                  % [1×3]
                y_cur   = y_cur_n .* y_std_ml + y_mean_ml;               % [1×3]
                bias_ml = P_del(:) - y_cur(:);
                % Optimise
                du0 = zeros(Nc_ml * 3, 1);
                lb_ml_v = repmat(-dr_max, Nc_ml*3, 1);
                ub_ml_v = repmat( dr_max, Nc_ml*3, 1);
                cost_ml = @(du) ml_mpc_cost_narx(du, net_state_ml, r_cur, y_cur_n, ...
                    u_mean_ml, u_std_ml, y_mean_ml, y_std_ml, P_ref, bias_ml, ...
                    net.ratio_min, net.ratio_max, Np_ml, Nc_ml, ml_p.P_min);
                [du_opt, ~] = fmincon(cost_ml, du0, [], [], [], [], ...
                    lb_ml_v, ub_ml_v, [], fmin_opts_ml);
            else
                % Original non-NARX path (ratio-only input)
                U_hist_n = (U_hist_ml - u_mean_ml) ./ u_std_ml;
                net_state_ml = resetState(lstm_net);
                [net_state_ml, ~] = predictAndUpdateState(net_state_ml, ...
                    {U_hist_n'}, 'MiniBatchSize', 1);
                u_cur_n = (r_cur - u_mean_ml) ./ u_std_ml;
                [net_state_ml, y_cur_cell] = predictAndUpdateState( ...
                    net_state_ml, {u_cur_n'}, 'MiniBatchSize', 1);
                y_cur_n = double(y_cur_cell{1}(:,end)');
                y_cur   = y_cur_n .* y_std_ml + y_mean_ml;
                bias_ml = P_del(:) - y_cur(:);
                du0 = zeros(Nc_ml * 3, 1);
                lb_ml_v = repmat(-dr_max, Nc_ml*3, 1);
                ub_ml_v = repmat( dr_max, Nc_ml*3, 1);
                cost_ml = @(du) ml_mpc_cost(du, net_state_ml, r_cur, ...
                    u_mean_ml, u_std_ml, y_mean_ml, y_std_ml, P_ref, bias_ml, ...
                    net.ratio_min, net.ratio_max, Np_ml, Nc_ml, ml_p.P_min);
                [du_opt, ~] = fmincon(cost_ml, du0, [], [], [], [], ...
                    lb_ml_v, ub_ml_v, [], fmin_opts_ml);
            end
            % Apply first control move
            r_cur = r_cur + du_opt(1:3)';
            r_cur = max(net.ratio_min(:)', min(net.ratio_max(:)', r_cur));
            r_cur_ml = r_cur(:);
            U_hist_ml = [U_hist_ml(2:end,:); r_cur];
            Y_hist_ml = [Y_hist_ml(2:end,:); P_del];

        %% ── Volterra MPC ─────────────────────────────────────────────────
        case 'Volterra MPC'
            % Output bias correction: step-disturbance estimate from measurement
            U_inc_hist = U_hist - repmat(u_op, p_mem, 1);   % [p_mem x 3] incremental
            y_pred_cur = zeros(v.ny, 1);
            for o_v = 1:v.ny
                y_pred_cur(o_v) = v.bias(o_v);
                for i_v = 1:p_mem
                    y_pred_cur(o_v) = y_pred_cur(o_v) + v.H1{o_v}(i_v,:) * U_inc_hist(p_mem+1-i_v,:)';
                end
                for i_v = 1:p_mem
                    for j_v = i_v:p_mem
                        y_pred_cur(o_v) = y_pred_cur(o_v) + ...
                            U_inc_hist(p_mem+1-i_v,:) * squeeze(v.H2{o_v}(:,:,i_v,j_v)) * U_inc_hist(p_mem+1-j_v,:)';
                    end
                end
            end
            bias_vol = P_del(:) - (y_pred_cur + y_op(:));   % [3x1]

            du0 = zeros(Nc_vol * 3, 1);
            lb_vol = repmat(-dr_max, Nc_vol*3, 1);
            ub_vol = repmat( dr_max, Nc_vol*3, 1);
            cost_vol = @(du) volterra_mpc_cost(du, U_inc_hist, v, P_ref, y_op, ...
                u_op, r_cur, net.ratio_min, net.ratio_max, Np_vol, Nc_vol, bias_vol);
            [du_opt, ~] = fmincon(cost_vol, du0, [], [], [], [], lb_vol, ub_vol, ...
                [], fmin_opts);
            % Apply first control move
            delta_r1 = du_opt(1:3)';
            r_cur = r_cur + delta_r1(:)';
            r_cur = max(net.ratio_min(:)', min(net.ratio_max(:)', r_cur));
            % Shift U_hist and append new ratio
            U_hist = [U_hist(2:end,:); r_cur];
    end

    %% Apply ratios and advance ODE
    n_cur = n_dist;
    for c = 1:3
        n_cur(net.comp_nodes(c), 3) = r_cur(c);
    end

    [t_seg, x_seg] = ode23s( ...
        @(t,y) ode_fun(t, y, N, p_net, n_cur, dx, sg, d, F, T), ...
        [t_k, t_k + Ts], x_cur, opts);

    x_cur = x_seg(end, :)';
    t_out(k) = t_k + Ts;
    P_out(k, :) = x_cur(del_idx)';
    r_out(k, :) = r_cur;

    steps_per_hour = round(3600 / Ts);
    if mod(k, steps_per_hour) == 0 || k == 1
        fprintf('  [%s] t=%.1fh  P=[%.2f %.2f %.2f] MPa  r=[%.3f %.3f %.3f]\n', ...
            ctrl_type, t_out(k)/3600, P_out(k,:)/1e6, r_out(k,:));
    end
end
end

%% ── Local: Weymouth cost with output bias correction ─────────────────────
function J = weymouth_cost_biased(r, P_ref, theta, P_min, bias)
r1=r(1); r2=r(2); r3=r(3);
phi = [1, r1^2, r2^2, r3^2, r1*r2, r1*r3, r2*r3];
P_pred = sqrt(max(zeros(1,3), phi * theta))' + bias;   % model + bias
J = sum((P_ref - P_pred).^2) / 1e12 + ...
    1e6 * sum(max(0, P_min - P_pred).^2) / 1e12;
end

%% ── Local: NARX-LSTM cost — feeds predictions back as pressure inputs ────
function J = ml_mpc_cost_narx(du, net0, r_cur, y_last_n, u_mean, u_std, y_mean, y_std, ...
    P_ref, bias, r_min, r_max, Np, Nc, P_min_val)
W_y = 1;
w_s = 1e4;
r_pred   = r_cur(:)';
y_prev_n = y_last_n(:)';   % [1×3] last normalized output (seed for NARX feedback)
net_k    = net0;
J = 0;
for step = 1:Np
    ci   = min(step, Nc);
    du_k = du((ci-1)*3+1 : ci*3)';
    r_pred = r_pred + du_k;
    r_pred = max(r_min(:)', min(r_max(:)', r_pred));
    u_k_n = (r_pred - u_mean) ./ u_std;
    x_k   = [u_k_n, y_prev_n]';   % [6×1] NARX input
    [net_k, y_k_cell] = predictAndUpdateState(net_k, {x_k}, 'MiniBatchSize', 1);
    y_k_n = double(y_k_cell{1}(:,end)');                  % [1×3] normalized, cast to double
    y_k   = y_k_n .* y_std + y_mean + bias(:)';           % [1×3] physical + bias
    J = J + W_y * sum((P_ref(:)' - y_k).^2) / 1e12;
    J = J + w_s * sum(max(0, P_min_val - y_k').^2) / 1e12;
    y_prev_n = y_k_n;   % feed prediction back for next NARX step
end
end

%% ── Local: ML MPC cost — LSTM stateful rollout + bias correction ─────────
function J = ml_mpc_cost(du, net0, r_cur, u_mean, u_std, y_mean, y_std, ...
    P_ref, bias, r_min, r_max, Np, Nc, P_min_val)
W_y = 1;
w_s = 1e4;
r_pred = r_cur(:)';
net_k  = net0;   % MATLAB value semantics: local copy of LSTM state
J = 0;
for step = 1:Np
    ci   = min(step, Nc);
    du_k = du((ci-1)*3+1 : ci*3)';
    r_pred = r_pred + du_k;
    r_pred = max(r_min(:)', min(r_max(:)', r_pred));
    u_k_n = (r_pred - u_mean) ./ u_std;       % [1x3]
    [net_k, y_k_n] = predictAndUpdateState(net_k, {u_k_n'}, 'MiniBatchSize', 1);
    y_k = double(y_k_n{1}(:,end)') .* y_std + y_mean + bias(:)';   % [1x3]
    J = J + W_y * sum((P_ref(:)' - y_k).^2) / 1e12;
    J = J + w_s * sum(max(0, P_min_val - y_k').^2) / 1e12;
end
end

%% ── Local: Volterra prediction cost with output bias correction ───────────
function J = volterra_mpc_cost(du, U_inc_hist, v, P_ref, y_op, u_op, r_cur, ...
    r_min, r_max, Np, Nc, bias)
p   = v.p_mem;
ny  = v.ny;
W_y = 1e-12;
w_s = 1e4;
P_min_ref = 5e6;

U_hist_pred = U_inc_hist;
r_pred      = r_cur(:)';

J = 0;
for step = 1:Np
    ci   = min(step, Nc);
    du_k = du((ci-1)*3+1 : ci*3)';

    r_pred  = r_pred + du_k;
    r_pred  = max(r_min', min(r_max', r_pred));
    u_inc_k = r_pred - u_op;

    U_hist_pred = [U_hist_pred(2:end,:); u_inc_k];

    y_pred_inc = zeros(ny, 1);
    for o = 1:ny
        y_pred_inc(o) = v.bias(o);
        for i = 1:p
            y_pred_inc(o) = y_pred_inc(o) + v.H1{o}(i,:) * U_hist_pred(p+1-i,:)';
        end
        for i = 1:p
            for j = i:p
                y_pred_inc(o) = y_pred_inc(o) + ...
                    U_hist_pred(p+1-i,:) * squeeze(v.H2{o}(:,:,i,j)) * U_hist_pred(p+1-j,:)';
            end
        end
    end
    y_pred = y_pred_inc + y_op(:) + bias;   % model + bias correction [3x1]

    J = J + W_y * sum((P_ref(:) - y_pred).^2);
    J = J + w_s * sum(max(0, P_min_ref - y_pred).^2);
end
end
