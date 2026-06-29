%load('comparison_results_all.mat');

net = network_definition();
del_idx = get_delivery_indices(net);
load('comparison_checkpoint.mat', 'x0', 'P_ss');
P_ref = P_ss(:)';

Ts = 300; n_steps = (8*3600)/Ts;
demand_nodes = [11, 12, 17];
demand_surge = [180, 150, 130] * 1.80;
n_dist = net.n;
for k = 1:3, n_dist(demand_nodes(k), 3) = demand_surge(k); end

models.lin = load('linear_mpc_model.mat');
models.nl  = load('nonlinear_mpc_model.mat');
models.vol = load('volterra_mpc_model.mat');
models.ml  = load('ml_mpc_model.mat');

fprintf('===== ML MPC =====\n'); tic;
[t_c, P_c, r_c] = run_closed_loop(net, n_dist, x0, 'ML MPC', Ts, n_steps, P_ref, del_idx, models);
elapsed = toc;
fprintf('  Finished in %.1f s\n', elapsed);

results(5).name    = 'ML MPC';
results(5).t       = t_c;
results(5).P       = P_c;
results(5).r       = r_c;
results(5).elapsed = elapsed;

save('comparison_results_all.mat', 'results', 'P_ref', 'net', 'Ts', ...
     'demand_nodes', 'demand_surge', 'demand_nom');
fprintf('Saved: comparison_results_all.mat\n');

%% ── Metrics table ────────────────────────────────────────────────────────
P_min = net.P_min;
fprintf('══════════════════════════════════════════════════════════\n');
fprintf('  ALL-CONTROLLER COMPARISON — DEMAND SURGE, P_min = %.0f MPa\n', P_min/1e6);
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
plot_all(results, P_ref, net, demand_nom, demand_surge);

%% ── Local: plotting ──────────────────────────────────────────────────────
function plot_all(results, P_ref, net, demand_nom, demand_surge)
nc    = length(results);
clrs  = lines(nc);
P_min = net.P_min;
del_names  = {'D2 — Industrial', 'D3 — Industrial', 'D4 — Industrial'};
comp_names = {'C1 ratio', 'C2 ratio', 'C3 ratio'};

figure('Name','All Controllers — Demand Surge','Position',[60 60 1400 900]);

for o = 1:3
    subplot(3,3,o); hold on; grid on; box on;
    for c = 1:nc
        t_h = results(c).t / 3600;
        plot(t_h, results(c).P(:,o)/1e6, 'Color', clrs(c,:), ...
            'LineWidth', 1.6, 'DisplayName', results(c).name);
    end
    yline(P_min/1e6,    'r--', 'LineWidth', 1.8, 'DisplayName', 'P_{min} = 10 MPa');
    yline(P_ref(o)/1e6, 'k:',  'LineWidth', 1.0, 'DisplayName', 'Setpoint');
    xlabel('Time [h]'); ylabel('Pressure [MPa]');
    title(del_names{o});
    if o == 1, legend('Location','southeast','FontSize',7); end
    all_P = cellfun(@(r) min(r.P(:,o)), num2cell(results));
    ylim([min([all_P/1e6, P_min/1e6]) - 0.2, max(P_ref)/1e6 + 0.4]);
end

for ci = 1:3
    subplot(3,3,3+ci); hold on; grid on; box on;
    for c = 1:nc
        t_h = results(c).t / 3600;
        plot(t_h, results(c).r(:,ci), 'Color', clrs(c,:), ...
            'LineWidth', 1.6, 'DisplayName', results(c).name);
    end
    yline(net.ratio_max(ci), 'r--', 'LineWidth', 1.2);
    yline(net.ratio_min(ci), 'b--', 'LineWidth', 1.2);
    xlabel('Time [h]'); ylabel('Ratio [-]');
    title(comp_names{ci});
    ylim([net.ratio_min(ci)-0.05, net.ratio_max(ci)+0.05]);
end

subplot(3,3,7); hold on; grid on; box on;
any_viol = false;
for c = 1:nc
    t_h  = results(c).t / 3600;
    viol = max(0, P_min - results(c).P);
    v_depth = max(viol,[],2)/1e6;
    plot(t_h, v_depth, 'Color', clrs(c,:), 'LineWidth', 1.6, ...
        'DisplayName', results(c).name);
    if max(v_depth) > 0, any_viol = true; end
end
if ~any_viol
    text(0.5, 0.5, 'No violations', 'Units','normalized', ...
        'HorizontalAlignment','center', 'FontSize', 11, 'Color', [0.3 0.6 0.3]);
end
xlabel('Time [h]'); ylabel('Violation depth [MPa]');
title('Worst-case P_{min} Violation');
legend('Location','northeast','FontSize',7);

subplot(3,3,8); hold on; grid on; box on;
for c = 1:nc
    t_h     = results(c).t / 3600;
    dr      = diff(results(c).r);
    eff_cum = [0; cumsum(sum(dr.^2, 2))];
    plot(t_h, eff_cum, 'Color', clrs(c,:), 'LineWidth', 1.6, ...
        'DisplayName', results(c).name);
end
xlabel('Time [h]'); ylabel('Cumul. \Deltar^2 [-]');
title('Cumulative Control Effort');
legend('Location','northwest','FontSize',7);

subplot(3,3,9); hold on; grid on; box on;
for c = 1:nc
    t_h   = results(c).t / 3600;
    P_avg = mean(results(c).P, 2) / 1e6;
    plot(t_h, P_avg, 'Color', clrs(c,:), 'LineWidth', 1.6, ...
        'DisplayName', results(c).name);
end
yline(P_min/1e6, 'r--', 'LineWidth', 1.6, 'DisplayName', 'P_{min}');
xlabel('Time [h]'); ylabel('Avg Pressure [MPa]');
title('Average Delivery Pressure');
legend('Location','southeast','FontSize',7);

sgtitle(sprintf(['All Controllers — Demand Surge (+80%%) with P_{min} = 10 MPa\n' ...
    'D2: %g→%g kg/s,  D3: %g→%g kg/s,  D4: %g→%g kg/s'], ...
    demand_nom(1), demand_surge(1), demand_nom(2), demand_surge(2), ...
    demand_nom(3), demand_surge(3)), 'FontSize', 11);
end
