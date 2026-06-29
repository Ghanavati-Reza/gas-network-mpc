%% run_comparison_15h.m
% Extended 15-hour closed-loop comparison: PID vs Linear MPC vs Nonlinear MPC
% under +80% industrial demand surge with P_min = 10.5 MPa.
%
% Purpose: verify whether Linear MPC's slow pressure drift eventually causes
% constraint violations, and confirm Nonlinear MPC long-term stability.
%
% Saves: comparison_results_15h.mat

clear; clc;
net = network_definition();
fprintf('P_min = %.1f MPa\n', net.P_min/1e6);

%% ── Parameters ───────────────────────────────────────────────────────────
Ts      = 300;
t_ctrl  = 15 * 3600;
n_steps = t_ctrl / Ts;

demand_nodes = [11,  12,  17];
demand_nom   = [180, 150, 130];
demand_surge = demand_nom * 1.80;

%% ── Setup ────────────────────────────────────────────────────────────────
del_idx = get_delivery_indices(net);

if isfile('comparison_checkpoint.mat')
    fprintf('Loading warm-up state from checkpoint...\n');
    load('comparison_checkpoint.mat', 'x0', 'P_ss');
else
    error('Run run_comparison.m first to generate the warm-up checkpoint.');
end
fprintf('Nominal delivery pressures: D2=%.2f  D3=%.2f  D4=%.2f MPa\n', P_ss/1e6);

P_ref  = P_ss(:)';
n_dist = net.n;
for k = 1:3
    n_dist(demand_nodes(k), 3) = demand_surge(k);
end
fprintf('Demand surge +80%% applied. Running 15-hour simulation.\n\n');

models.lin = load('linear_mpc_model.mat');
models.nl  = load('nonlinear_mpc_model.mat');
models.vol = load('volterra_mpc_model.mat');   % not used but required by run_closed_loop

%% ── Run ──────────────────────────────────────────────────────────────────
ctrl_names = {'PID', 'Linear MPC', 'Nonlinear MPC'};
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

save('comparison_results_15h.mat', 'results', 'P_ref', 'net', 'Ts', ...
     'demand_nodes', 'demand_surge', 'demand_nom');
fprintf('Results saved: comparison_results_15h.mat\n\n');

%% ── Metrics ──────────────────────────────────────────────────────────────
P_min = net.P_min;
fprintf('══════════════════════════════════════════════════════════\n');
fprintf('  15-HOUR COMPARISON — DEMAND SURGE, P_min = %.1f MPa\n', P_min/1e6);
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

%% ── Plot ─────────────────────────────────────────────────────════════════
nc   = length(results);
clrs = lines(nc);
del_names  = {'D2 — Industrial', 'D3 — Industrial', 'D4 — Industrial'};
comp_names = {'C1 ratio', 'C2 ratio', 'C3 ratio'};

figure('Name','15h Comparison','Position',[60 60 1400 860]);

for o = 1:3
    subplot(3,3,o); hold on; grid on; box on;
    for c = 1:nc
        plot(results(c).t/3600, results(c).P(:,o)/1e6, ...
            'Color', clrs(c,:), 'LineWidth', 1.6, 'DisplayName', results(c).name);
    end
    yline(P_min/1e6,    'r--', 'LineWidth', 1.8, 'DisplayName', sprintf('P_{min} = %.1f MPa', P_min/1e6));
    yline(P_ref(o)/1e6, 'k:',  'LineWidth', 1.0, 'DisplayName', 'Setpoint');
    xlabel('Time [h]'); ylabel('Pressure [MPa]'); title(del_names{o});
    if o == 1, legend('Location','southeast','FontSize',8); end
    all_P = cellfun(@(r) min(r.P(:,o)), num2cell(results));
    ylim([min([all_P/1e6, P_min/1e6]) - 0.3, max(P_ref)/1e6 + 0.5]);
end

for ci = 1:3
    subplot(3,3,3+ci); hold on; grid on; box on;
    for c = 1:nc
        plot(results(c).t/3600, results(c).r(:,ci), ...
            'Color', clrs(c,:), 'LineWidth', 1.6, 'DisplayName', results(c).name);
    end
    yline(net.ratio_max(ci), 'r--', 'LineWidth', 1.2);
    yline(net.ratio_min(ci), 'b--', 'LineWidth', 1.2);
    xlabel('Time [h]'); ylabel('Ratio [-]'); title(comp_names{ci});
    ylim([net.ratio_min(ci)-0.05, net.ratio_max(ci)+0.05]);
end

subplot(3,3,7); hold on; grid on; box on;
for c = 1:nc
    viol = max(0, P_min - results(c).P);
    plot(results(c).t/3600, max(viol,[],2)/1e6, ...
        'Color', clrs(c,:), 'LineWidth', 1.6, 'DisplayName', results(c).name);
end
xlabel('Time [h]'); ylabel('Violation depth [MPa]');
title(sprintf('Worst-case P_{min} Violation (%.1f MPa)', P_min/1e6));
legend('Location','northeast','FontSize',8);

subplot(3,3,8); hold on; grid on; box on;
for c = 1:nc
    dr      = diff(results(c).r);
    eff_cum = [0; cumsum(sum(dr.^2, 2))];
    plot(results(c).t/3600, eff_cum, ...
        'Color', clrs(c,:), 'LineWidth', 1.6, 'DisplayName', results(c).name);
end
xlabel('Time [h]'); ylabel('Cumul. \Deltar^2 [-]');
title('Cumulative Control Effort');
legend('Location','northwest','FontSize',8);

subplot(3,3,9); hold on; grid on; box on;
for c = 1:nc
    plot(results(c).t/3600, mean(results(c).P,2)/1e6, ...
        'Color', clrs(c,:), 'LineWidth', 1.6, 'DisplayName', results(c).name);
end
yline(P_min/1e6, 'r--', 'LineWidth', 1.6);
xlabel('Time [h]'); ylabel('Avg Pressure [MPa]');
title('Average Delivery Pressure');
legend('Location','southeast','FontSize',8);

sgtitle(sprintf(['15-Hour Comparison — Demand Surge (+80%%)  P_{min} = %.1f MPa\n' ...
    'D2: %g→%g kg/s,  D3: %g→%g kg/s,  D4: %g→%g kg/s'], P_min/1e6, ...
    demand_nom(1), demand_surge(1), demand_nom(2), demand_surge(2), ...
    demand_nom(3), demand_surge(3)), 'FontSize', 11);
