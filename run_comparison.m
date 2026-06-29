%% run_comparison.m
% Closed-loop comparison: Linear MPC vs Nonlinear MPC vs Volterra MPC vs PID
%
% Scenario: System runs at nominal for 1 h (warm-up), then at t=0 of the
% control phase all supply pressures drop simultaneously (simulating upstream
% field depletion / supply disruption).  Controllers must increase compressor
% ratios to keep industrial delivery pressures above the contract minimum of
% 5 MPa.
%
% Disturbance applied:
%   S1 (node 1):  12.0 MPa → 9.0 MPa  (-25%)
%   S2 (node 3):  11.0 MPa → 8.5 MPa  (-23%)
%   S3 (node 13): 10.5 MPa → 8.0 MPa  (-24%)
%   S4 (node 19): 10.0 MPa → 7.5 MPa  (-25%)
%
% Controlled outputs: delivery pressures P_D2, P_D3, P_D4 [Pa]
% Manipulated inputs:  compressor ratios r_C1, r_C2, r_C3 [-]

%clear; clc;
net = network_definition();

checkpoint_file = 'comparison_checkpoint.mat';

%% ── Parameters ───────────────────────────────────────────────────────────
Ts      = 300;           % control step [s]
t_warm  = 3600;          % warm-up duration [s]
t_ctrl  = 8 * 3600;      % control window [s]
n_steps = t_ctrl / Ts;   % number of control steps

% Supply pressure drop (disturbance)
dist_nodes = [1,  3,  13,  19];
dist_P     = [9e6, 8.5e6, 8e6, 7.5e6];

%% ── Delivery state indices ───────────────────────────────────────────────
del_idx = get_delivery_indices(net);

%% ── Warm-up: reach steady state at nominal conditions ───────────────────
if isfile(checkpoint_file)
    fprintf('Loading warm-up state from checkpoint...\n');
    load(checkpoint_file, 'x0', 'P_ss');
else
    fprintf('Running warm-up (1 h at nominal ratios)...\n');
    step_dt = 600;
    t_wu  = (0:step_dt:t_warm)';
    r_wu  = repmat(net.ratio_nom', length(t_wu), 1);
    [~, ~, ~, x_warm] = run_open_loop(net, t_wu, r_wu, true);
    x0   = x_warm(end, :)';
    P_ss = x0(del_idx);
    save(checkpoint_file, 'x0', 'P_ss');
    fprintf('Checkpoint saved.\n');
end
fprintf('Nominal delivery pressures: D2=%.2f  D3=%.2f  D4=%.2f MPa\n', P_ss/1e6);

%% ── Setpoints: track nominal steady-state pressures ────────────────────
P_ref = P_ss(:)';   % [1x3]

%% ── Build disturbed node matrix ─────────────────────────────────────────
n_dist = net.n;
for k = 1:length(dist_nodes)
    n_dist(dist_nodes(k), 3) = dist_P(k);
end
fprintf('Supply pressures reduced. Starting closed-loop runs.\n\n');

%% ── Load MPC models ──────────────────────────────────────────────────────
models.lin = load('linear_mpc_model.mat');
models.nl  = load('nonlinear_mpc_model.mat');
models.vol = load('volterra_mpc_model.mat');

%% ── Run each controller ──────────────────────────────────────────────────
ctrl_names = {'PID', 'Linear MPC', 'Nonlinear MPC', 'Volterra MPC'};
results    = struct();

for c = 1:length(ctrl_names)
    name = ctrl_names{c};
    fprintf('===== %s =====\n', name);
    tic;
    [t_c, P_c, r_c] = run_closed_loop(net, n_dist, x0, name, Ts, n_steps, ...
        P_ref, del_idx, models);
    elapsed = toc;
    fprintf('  Finished in %.1f s\n\n', elapsed);
    results(c).name    = name;
    results(c).t       = t_c;
    results(c).P       = P_c;   % [n_steps x 3]
    results(c).r       = r_c;   % [n_steps x 3]
    results(c).elapsed = elapsed;
end

save('comparison_results.mat', 'results', 'P_ref', 'net', 'Ts');
fprintf('Results saved: comparison_results.mat\n\n');

%% ── Metrics table ────────────────────────────────────────────────────────
P_min = net.P_min;
fprintf('══════════════════════════════════════════════════════════\n');
fprintf('  COMPARISON METRICS\n');
fprintf('  %-15s  %-12s  %-14s  %-12s  %-10s\n', ...
    'Controller','MaxViol(MPa)','ViolTime(min)','CtrlEffort','WallTime(s)');
fprintf('  %-15s  %-12s  %-14s  %-12s  %-10s\n', ...
    repmat('-',1,15),repmat('-',1,12),repmat('-',1,14),repmat('-',1,12),repmat('-',1,10));
for c = 1:length(ctrl_names)
    P    = results(c).P;
    r    = results(c).r;
    viol = max(0, P_min - P);
    max_v   = max(viol(:)) / 1e6;
    t_v_min = sum(any(viol > 1e3, 2)) * Ts / 60;   % steps with >1kPa violation
    effort  = sum(sum(diff(r).^2));
    fprintf('  %-15s  %-12.4f  %-14.1f  %-12.6f  %-10.1f\n', ...
        results(c).name, max_v, t_v_min, effort, results(c).elapsed);
end
fprintf('══════════════════════════════════════════════════════════\n\n');

%% ── Plots ────────────────────────────────────────────════════════════════
plot_comparison(results, P_ref, net);

%% ── Local: plotting ──────────────────────────────────────────────────────
function plot_comparison(results, P_ref, net)
nc    = length(results);
clrs  = lines(nc);
P_min = net.P_min;
del_names = {'D2 — Industrial', 'D3 — Industrial', 'D4 — Industrial'};
comp_names = {'C1 ratio', 'C2 ratio', 'C3 ratio'};

figure('Name','Closed-Loop Comparison','Position',[60 60 1400 860]);

%% Row 1: delivery pressures
for o = 1:3
    subplot(3,3,o); hold on; grid on; box on;
    for c = 1:nc
        t_h = results(c).t / 3600;
        plot(t_h, results(c).P(:,o)/1e6, 'Color', clrs(c,:), ...
            'LineWidth', 1.6, 'DisplayName', results(c).name);
    end
    yline(P_min/1e6,  'r--', 'LineWidth', 1.4, 'DisplayName', 'P_{min}');
    yline(P_ref(o)/1e6, 'k:', 'LineWidth', 1.0, 'DisplayName', 'Setpoint');
    xlabel('Time [h]'); ylabel('Pressure [MPa]');
    title(del_names{o});
    if o == 1, legend('Location','southeast','FontSize',7); end
    ylim_lo = min(P_min/1e6 - 0.5, min(cellfun(@(c) min(c.P(:,o)), num2cell(results))/1e6));
    ylim([ylim_lo, max(P_ref)/1e6 + 1]);
end

%% Row 2: compressor ratios
for ci = 1:3
    subplot(3,3,3+ci); hold on; grid on; box on;
    for c = 1:nc
        t_h = results(c).t / 3600;
        plot(t_h, results(c).r(:,ci), 'Color', clrs(c,:), ...
            'LineWidth', 1.6, 'DisplayName', results(c).name);
    end
    yline(net.ratio_max(ci), 'r--', 'LineWidth', 1.2, 'DisplayName', 'r_{max}');
    yline(net.ratio_min(ci), 'b--', 'LineWidth', 1.2, 'DisplayName', 'r_{min}');
    xlabel('Time [h]'); ylabel('Ratio [-]');
    title(comp_names{ci});
    ylim([net.ratio_min(ci)-0.05, net.ratio_max(ci)+0.05]);
end

%% Row 3: worst-case violation + cumulative control effort
subplot(3,3,7); hold on; grid on; box on;
for c = 1:nc
    t_h  = results(c).t / 3600;
    viol = max(0, P_min - results(c).P);
    plot(t_h, max(viol,[],2)/1e6, 'Color', clrs(c,:), ...
        'LineWidth', 1.6, 'DisplayName', results(c).name);
end
xlabel('Time [h]'); ylabel('Violation [MPa]');
title('Worst-case P_{min} Violation');
legend('Location','northeast','FontSize',7); grid on;

subplot(3,3,8); hold on; grid on; box on;
for c = 1:nc
    t_h  = results(c).t / 3600;
    dr   = diff(results(c).r);
    effort_cum = [0; cumsum(sum(dr.^2, 2))];
    plot(t_h, effort_cum, 'Color', clrs(c,:), ...
        'LineWidth', 1.6, 'DisplayName', results(c).name);
end
xlabel('Time [h]'); ylabel('Cumul. \Deltar^2 [-]');
title('Cumulative Control Effort');
legend('Location','northwest','FontSize',7); grid on;

subplot(3,3,9); hold on; grid on; box on;
for c = 1:nc
    t_h = results(c).t / 3600;
    P_avg = mean(results(c).P, 2) / 1e6;
    plot(t_h, P_avg, 'Color', clrs(c,:), ...
        'LineWidth', 1.6, 'DisplayName', results(c).name);
end
yline(P_min/1e6, 'r--', 'LineWidth', 1.4);
xlabel('Time [h]'); ylabel('Avg Pressure [MPa]');
title('Average Delivery Pressure');
legend('Location','southeast','FontSize',7); grid on;

sgtitle(sprintf(['Closed-Loop Performance — Supply Pressure Drop Disturbance\n' ...
    'S1: 12→9 MPa,  S2: 11→8.5 MPa,  S3: 10.5→8 MPa,  S4: 10→7.5 MPa']), ...
    'FontSize', 11);
end
