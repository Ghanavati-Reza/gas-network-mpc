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
