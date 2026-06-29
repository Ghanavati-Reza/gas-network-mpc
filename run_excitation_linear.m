%% run_excitation_linear.m
% Runs warm-up and excitation simulation for the linear MPC parameterization
% and saves the results to linear_mpc_checkpoint.mat.
%
% Run this once. Then run parameterize_linear_mpc.m as many times as needed
% without repeating the simulation.

clear; clc;
net = network_definition();

%% Settings (must match parameterize_linear_mpc.m)
t_warm  = 6 * 3600;
t_exp   = 48 * 3600;
step_dt = 3600;
r_nom   = net.ratio_nom';

%% Warm-up
fprintf('Running warm-up (%d h)...\n', t_warm/3600);
t_warm_steps = (0 : step_dt : t_warm)';
r_warm = repmat(r_nom, length(t_warm_steps), 1);
[~, P_w] = run_open_loop(net, t_warm_steps, r_warm);
P_ss = P_w(end, :);
fprintf('Steady-state delivery pressures: D2=%.2f MPa  D3=%.2f MPa  D4=%.2f MPa\n', ...
    P_ss / 1e6);

%% Excitation
fprintf('Running excitation (%d h)...\n', t_exp/3600);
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

t_exc_steps = t_warm + (0 : step_dt : (n_steps_exc-1)*step_dt)';
[t_exc, P_exc, r_hist] = run_open_loop(net, t_exc_steps, r_exc);

%% Save
save('linear_mpc_checkpoint.mat', 't_exc', 'P_exc', 'r_hist', 'P_ss');
fprintf('Saved: linear_mpc_checkpoint.mat\n');
