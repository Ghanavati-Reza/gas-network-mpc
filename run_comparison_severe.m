%% run_comparison_severe.m
% Closed-loop comparison under a SEVERE supply pressure disturbance designed
% to push delivery pressures below the P_min = 5 MPa contract minimum.
%
% Disturbance applied (more aggressive than run_comparison.m):
%   S1 (node 1):  12.0 MPa → 6.5 MPa  (-46%)
%   S2 (node 3):  11.0 MPa → 6.0 MPa  (-45%)
%   S3 (node 13): 10.5 MPa → 6.0 MPa  (-43%)
%   S4 (node 19): 10.0 MPa → 5.5 MPa  (-45%)
%
% Results saved to: comparison_results_severe.mat  (does NOT overwrite
% comparison_results.mat from the nominal disturbance run)

clear; clc;
net = network_definition();

checkpoint_file = 'comparison_checkpoint.mat';   % reuse warm-up state

%% ── Parameters ───────────────────────────────────────────────────────────
Ts      = 300;
t_ctrl  = 8 * 3600;
n_steps = t_ctrl / Ts;

% Severe supply pressure drop
dist_nodes = [1,    3,    13,   19  ];
dist_P     = [6.5e6, 6.0e6, 6.0e6, 5.5e6];

%% ── Delivery state indices ───────────────────────────────────────────────
del_idx = get_delivery_indices(net);

%% ── Load warm-up state (from previous run) ───────────────────────────────
if isfile(checkpoint_file)
    fprintf('Loading warm-up state from checkpoint...\n');
    load(checkpoint_file, 'x0', 'P_ss');
else
    error('Run run_comparison.m first to generate the warm-up checkpoint.');
end
fprintf('Nominal delivery pressures: D2=%.2f  D3=%.2f  D4=%.2f MPa\n', P_ss/1e6);

P_ref = P_ss(:)';

%% ── Build severely disturbed node matrix ─────────────────────────────────
n_dist = net.n;
for k = 1:length(dist_nodes)
    n_dist(dist_nodes(k), 3) = dist_P(k);
end
fprintf('Severe supply drop applied. Starting closed-loop runs.\n\n');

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
    results(c).P       = P_c;
    results(c).r       = r_c;
    results(c).elapsed = elapsed;
end

save('comparison_results_severe.mat', 'results', 'P_ref', 'net', 'Ts', 'dist_P', 'dist_nodes');
fprintf('Results saved: comparison_results_severe.mat\n\n');

%% ── Metrics table ────────────────────────────────────────────────────────
P_min = net.P_min;
fprintf('══════════════════════════════════════════════════════════\n');
fprintf('  COMPARISON METRICS — SEVERE DISTURBANCE\n');
fprintf('  %-15s  %-12s  %-14s  %-12s  %-10s\n', ...
    'Controller','MaxViol(MPa)','ViolTime(min)','CtrlEffort','WallTime(s)');
fprintf('  %-15s  %-12s  %-14s  %-12s  %-10s\n', ...
    repmat('-',1,15),repmat('-',1,12),repmat('-',1,14),repmat('-',1,12),repmat('-',1,10));
for c = 1:length(ctrl_names)
    P       = results(c).P;
    r       = results(c).r;
    viol    = max(0, P_min - P);
    max_v   = max(viol(:)) / 1e6;
    t_v_min = sum(any(viol > 1e3, 2)) * Ts / 60;
    effort  = sum(sum(diff(r).^2));
    fprintf('  %-15s  %-12.4f  %-14.1f  %-12.6f  %-10.1f\n', ...
        results(c).name, max_v, t_v_min, effort, results(c).elapsed);
end
fprintf('══════════════════════════════════════════════════════════\n\n');

%% ── Plots ────────────────────────────────────────────────────────────────
plot_comparison_severe(results, P_ref, net, dist_P);

%% ── Local: plotting ──────────────────────────────────────────────────────
function plot_comparison_severe(results, P_ref, net, dist_P)
nc    = length(results);
clrs  = lines(nc);
P_min = net.P_min;
del_names  = {'D2 — Industrial', 'D3 — Industrial', 'D4 — Industrial'};
comp_names = {'C1 ratio', 'C2 ratio', 'C3 ratio'};

figure('Name','Closed-Loop Comparison — Severe Disturbance','Position',[60 60 1400 860]);

%% Row 1: delivery pressures
for o = 1:3
    subplot(3,3,o); hold on; grid on; box on;
    for c = 1:nc
        t_h = results(c).t / 3600;
        plot(t_h, results(c).P(:,o)/1e6, 'Color', clrs(c,:), ...
            'LineWidth', 1.6, 'DisplayName', results(c).name);
    end
    yline(P_min/1e6,   'r--', 'LineWidth', 1.6, 'DisplayName', 'P_{min} (contract)');
    yline(P_ref(o)/1e6, 'k:', 'LineWidth', 1.0, 'DisplayName', 'Setpoint');
    xlabel('Time [h]'); ylabel('Pressure [MPa]');
    title(del_names{o});
    if o == 1, legend('Location','southeast','FontSize',7); end
    all_P = cellfun(@(r) min(r.P(:,o)), num2cell(results));
    ylim([min(all_P)/1e6 - 0.3, max(P_ref)/1e6 + 0.5]);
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

%% Row 3: violation depth, cumulative effort, average pressure
subplot(3,3,7); hold on; grid on; box on;
for c = 1:nc
    t_h  = results(c).t / 3600;
    viol = max(0, P_min - results(c).P);
    plot(t_h, max(viol,[],2)/1e6, 'Color', clrs(c,:), ...
        'LineWidth', 1.6, 'DisplayName', results(c).name);
end
xlabel('Time [h]'); ylabel('Violation depth [MPa]');
title('Worst-case P_{min} Violation');
legend('Location','northeast','FontSize',7);

subplot(3,3,8); hold on; grid on; box on;
for c = 1:nc
    t_h       = results(c).t / 3600;
    dr        = diff(results(c).r);
    effort_c  = [0; cumsum(sum(dr.^2, 2))];
    plot(t_h, effort_c, 'Color', clrs(c,:), ...
        'LineWidth', 1.6, 'DisplayName', results(c).name);
end
xlabel('Time [h]'); ylabel('Cumul. \Deltar^2 [-]');
title('Cumulative Control Effort');
legend('Location','northwest','FontSize',7);

subplot(3,3,9); hold on; grid on; box on;
for c = 1:nc
    t_h   = results(c).t / 3600;
    P_avg = mean(results(c).P, 2) / 1e6;
    plot(t_h, P_avg, 'Color', clrs(c,:), ...
        'LineWidth', 1.6, 'DisplayName', results(c).name);
end
yline(P_min/1e6, 'r--', 'LineWidth', 1.4, 'DisplayName', 'P_{min}');
xlabel('Time [h]'); ylabel('Avg Pressure [MPa]');
title('Average Delivery Pressure');
legend('Location','southeast','FontSize',7);

sgtitle(sprintf(['Closed-Loop Performance — SEVERE Supply Pressure Drop\n' ...
    'S1: 12→%.1f MPa,  S2: 11→%.1f MPa,  S3: 10.5→%.1f MPa,  S4: 10→%.1f MPa'], ...
    dist_P/1e6), 'FontSize', 11);
end
