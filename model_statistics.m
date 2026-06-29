%% model_statistics.m
% Prints a summary of all four identified MPC models.

fprintf('\n========================================================\n');
fprintf('          MPC MODEL IDENTIFICATION STATISTICS\n');
fprintf('========================================================\n\n');

%% ── 1. Linear MPC (n4sid) ───────────────────────────────────────────────
fprintf('── 1. LINEAR MPC (n4sid)  ──────────────────────────────\n');
d = load('linear_mpc_model.mat');

fprintf('  Identified model orders tested : %s\n', num2str(d.orders));
fprintf('  Validation fit per order       :\n');
for k = 1:length(d.orders)
    fprintf('    order %2d  →  %.1f%%\n', d.orders(k), d.fit_pct(k));
end
[best_fit, best_k] = max(d.fit_pct);
fprintf('  Best order                     : %d\n', d.orders(best_k));
fprintf('  Best avg validation fit        : %.1f%%\n', best_fit);

sys = d.sys_id;
fprintf('  State-space dimensions         : %d states, %d inputs, %d outputs\n', ...
    order(sys), size(sys,2), size(sys,1));
fprintf('  Sample time Ts                 : %.0f s\n', d.Ts);
fprintf('  Prediction horizon             : %d steps (%.1f h)\n', ...
    d.mpc_ctrl.PredictionHorizon, d.mpc_ctrl.PredictionHorizon * d.Ts / 3600);
fprintf('  Control horizon                : %d steps\n', d.mpc_ctrl.ControlHorizon);
fprintf('  Nominal delivery pressures     : D2=%.3f  D3=%.3f  D4=%.3f MPa\n', ...
    d.op.y_nom / 1e6);
fprintf('  Nominal compressor ratios      : C1=%.3f  C2=%.3f  C3=%.3f\n', ...
    d.op.u_nom);
fprintf('\n');

%% ── 2. Nonlinear MPC (Weymouth) ─────────────────────────────────────────
fprintf('── 2. NONLINEAR MPC (Weymouth steady-state map)  ───────\n');
d = load('nonlinear_mpc_model.mat');

fprintf('  Fit method                     : OLS regression on P^2 = phi(r)*theta\n');
fprintf('  Regressors                     : %s\n', ...
    strjoin(d.weymouth.feature_names, ',  '));
fprintf('  Sweep points used              : %d\n', size(d.r_sweep, 1));
fprintf('  Fit RMSE (pressure)            : D2=%.0f Pa  D3=%.0f Pa  D4=%.0f Pa\n', ...
    d.rmse);
fprintf('  Fit RMSE (pressure)            : D2=%.2f kPa  D3=%.2f kPa  D4=%.2f kPa\n', ...
    d.rmse / 1e3);
fprintf('  Sample time Ts                 : %.0f s\n', d.Ts);
fprintf('  Prediction horizon             : %d steps (%.1f h)\n', ...
    d.nlmpc_ctrl.PredictionHorizon, d.nlmpc_ctrl.PredictionHorizon * d.Ts / 3600);
fprintf('  Control horizon                : %d steps\n', d.nlmpc_ctrl.ControlHorizon);
fprintf('  Nominal delivery pressures     : D2=%.3f  D3=%.3f  D4=%.3f MPa\n', ...
    d.op.y_nom / 1e6);
fprintf('  Nominal compressor ratios      : C1=%.3f  C2=%.3f  C3=%.3f\n', ...
    d.op.x_nom');
fprintf('\n');

%% ── 3. Volterra MPC ─────────────────────────────────────────────────────
fprintf('── 3. VOLTERRA MPC (2nd-order series)  ─────────────────\n');
d = load('volterra_mpc_model.mat');

v = d.volterra;
n_phi = 1 + v.p_mem * v.nu + (v.p_mem*(v.p_mem+1)/2) * v.nu^2;
fprintf('  Model type                     : 2nd-order Volterra series\n');
fprintf('  Memory length p                : %d steps (%.0f min)\n', ...
    v.p_mem, v.p_mem * v.Ts / 60);
fprintf('  Inputs / outputs               : %d / %d\n', v.nu, v.ny);
fprintf('  Parameters per output          :\n');
fprintf('    1st-order terms              : %d\n', v.p_mem * v.nu);
fprintf('    2nd-order terms              : %d\n', (v.p_mem*(v.p_mem+1)/2) * v.nu^2);
fprintf('    Total (incl. bias)           : %d\n', n_phi);
fprintf('  Identification                 : ridge regression (auto-scaled lambda)\n');

% Recompute fit from saved data
Y_hat = d.Phi * d.Theta;
for o = 1:v.ny
    ss_tot  = sum((d.Y_reg(:,o) - mean(d.Y_reg(:,o))).^2);
    ss_res  = sum((d.Y_reg(:,o) - Y_hat(:,o)).^2);
    fit_o   = 100*(1 - sqrt(ss_res / ss_tot));
    fprintf('  Training fit  output %d         : %.1f%%\n', o, fit_o);
end
fprintf('  Sample time Ts                 : %.0f s\n', v.Ts);
fprintf('  Prediction horizon             : %d steps (%.1f h)\n', ...
    d.mpc_params.PredictionHorizon, d.mpc_params.PredictionHorizon * v.Ts / 3600);
fprintf('  Control horizon                : %d steps\n', d.mpc_params.ControlHorizon);
fprintf('  Nominal compressor ratios      : C1=%.3f  C2=%.3f  C3=%.3f\n', ...
    v.u_op);
fprintf('  Nominal delivery pressures     : D2=%.3f  D3=%.3f  D4=%.3f MPa\n', ...
    v.y_op / 1e6);
fprintf('\n');

%% ── 4. ML MPC (LSTM) ────────────────────────────────────────────────────
fprintf('── 4. ML MPC (stacked LSTM)  ───────────────────────────\n');
d = load('ml_mpc_model.mat');

layers = d.layers;
fprintf('  Architecture                   :\n');
for i = 1:length(layers)
    lname = layers(i).Name;
    ltype = class(layers(i));
    ltype = regexp(ltype, '\w+$', 'match', 'once');  % last part of class name
    if isprop(layers(i), 'NumHiddenUnits')
        extra = sprintf('hidden=%d', layers(i).NumHiddenUnits);
    elseif isprop(layers(i), 'Probability')
        extra = sprintf('rate=%.0f%%', layers(i).Probability*100);
    elseif isprop(layers(i), 'OutputSize')
        extra = sprintf('out=%d', layers(i).OutputSize);
    elseif isprop(layers(i), 'InputSize')
        extra = sprintf('in=%d', layers(i).InputSize);
    else
        extra = '';
    end
    fprintf('    [%d] %-8s  %-35s  %s\n', i, lname, ltype, extra);
end

info = d.train_info;
final_val_rmse = info.FinalValidationRMSE;
final_trn_rmse = info.TrainingRMSE(end);
n_epochs = info.OutputNetworkIteration;
fprintf('  Epochs trained                 : %d\n', n_epochs);
fprintf('  Final mini-batch RMSE          : %.4f MPa\n', final_trn_rmse);
fprintf('  Final validation RMSE          : %.4f MPa\n', final_val_rmse);
fprintf('  Sample time Ts                 : %.0f s\n', d.Ts);
fprintf('  Prediction horizon             : %d steps (%.1f h)\n', ...
    d.ml_params.PredictionHorizon, d.ml_params.PredictionHorizon * d.Ts / 3600);
fprintf('  Control horizon                : %d steps\n', d.ml_params.ControlHorizon);
fprintf('  Nominal delivery pressures     : D2=%.3f  D3=%.3f  D4=%.3f MPa\n', ...
    d.op.y_nom / 1e6);
fprintf('  Nominal compressor ratios      : C1=%.3f  C2=%.3f  C3=%.3f\n', ...
    d.op.u_nom);
fprintf('  Input normalisation (mean)     : C1=%.4f  C2=%.4f  C3=%.4f\n', d.ml_params.u_mean);
fprintf('  Input normalisation (std)      : C1=%.4f  C2=%.4f  C3=%.4f\n', d.ml_params.u_std);
fprintf('  Output normalisation (mean)    : D2=%.3f  D3=%.3f  D4=%.3f MPa\n', d.ml_params.y_mean/1e6);
fprintf('  Output normalisation (std)     : D2=%.3f  D3=%.3f  D4=%.3f MPa\n', d.ml_params.y_std/1e6);
fprintf('\n');

%% ── Summary table ───────────────────────────────────────────────────────
fprintf('========================================================\n');
fprintf('  SUMMARY\n');
fprintf('  %-20s  %-12s  %-10s  %-10s\n', 'Model', 'Type', 'Best fit', 'Ts (s)');
fprintf('  %-20s  %-12s  %-10s  %-10s\n', repmat('-',1,20), repmat('-',1,12), ...
    repmat('-',1,10), repmat('-',1,10));

d1 = load('linear_mpc_model.mat');
d2 = load('nonlinear_mpc_model.mat');
d3 = load('volterra_mpc_model.mat');
d4 = load('ml_mpc_model.mat');

[best1, k1] = max(d1.fit_pct);
rmse2 = d2.rmse;
Y_hat3 = d3.Phi * d3.Theta;
fits3 = zeros(1,3);
for o=1:3
    ss_t = sum((d3.Y_reg(:,o)-mean(d3.Y_reg(:,o))).^2);
    ss_r = sum((d3.Y_reg(:,o)-Y_hat3(:,o)).^2);
    fits3(o) = 100*(1-sqrt(ss_r/ss_t));
end

fprintf('  %-20s  %-12s  %.1f%%       %-10.0f\n', 'Linear MPC', 'n4sid SS', best1, d1.Ts);
fprintf('  %-20s  %-12s  %.1f kPa RMSE %-10.0f\n', 'Nonlinear MPC', 'Weymouth', mean(rmse2)/1e3, d2.Ts);
fprintf('  %-20s  %-12s  %.1f%%       %-10.0f\n', 'Volterra MPC', '2nd-order', mean(fits3), d3.volterra.Ts);
fprintf('  %-20s  %-12s  %.4f RMSE  %-10.0f\n', 'ML MPC (LSTM)', 'Stacked LSTM', d4.train_info.FinalValidationRMSE, d4.Ts);
fprintf('========================================================\n\n');
