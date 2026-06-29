function write_weymouth_fcns(theta, Ts, P_min, r_min, r_max)
% Writes weymouth_state_fcn.m, weymouth_output_fcn.m, weymouth_cost_fcn.m
% These are required by the nlmpc object in parameterize_nonlinear_mpc.m.

%-- State function: x(k+1) = clamp(x(k) + u(k)*Ts, r_min, r_max)
fid = fopen('weymouth_state_fcn.m','w');
fprintf(fid, 'function xk1 = weymouth_state_fcn(xk, uk, theta, Ts)\n');
fprintf(fid, 'r_min = [%.6f; %.6f; %.6f];\n', r_min);
fprintf(fid, 'r_max = [%.6f; %.6f; %.6f];\n', r_max);
fprintf(fid, 'xk1 = min(max(xk + uk*Ts, r_min), r_max);\n');
fprintf(fid, 'end\n');
fclose(fid);

%-- Output function: y = sqrt(max(0, Phi(x)*theta))
fid = fopen('weymouth_output_fcn.m','w');
fprintf(fid, 'function yk = weymouth_output_fcn(xk, uk, theta, Ts)\n');
fprintf(fid, 'r1=xk(1); r2=xk(2); r3=xk(3);\n');
fprintf(fid, 'phi = [1, r1^2, r2^2, r3^2, r1*r2, r1*r3, r2*r3];\n');
fprintf(fid, 'yk = sqrt(max(zeros(1,3), phi * theta))'';\n');
fprintf(fid, 'end\n');
fclose(fid);

%-- Custom cost: soft penalty for P < P_min
fid = fopen('weymouth_cost_fcn.m','w');
fprintf(fid, 'function J = weymouth_cost_fcn(X,U,e,data,theta,Ts)\n');
fprintf(fid, 'P_min = %.6e;\n', P_min);
fprintf(fid, 'w_soft = 1e10;\n');
fprintf(fid, 'J = 0;\n');
fprintf(fid, 'p = data.PredictionHorizon;\n');
fprintf(fid, 'for k = 1:p\n');
fprintf(fid, '  xk = X(k,:)'';\n');
fprintf(fid, '  yk = weymouth_output_fcn(xk, [], theta, Ts);\n');
fprintf(fid, '  viol = max(0, P_min - yk);\n');
fprintf(fid, '  J = J + w_soft * sum(viol.^2);\n');
fprintf(fid, 'end\n');
fprintf(fid, 'end\n');
fclose(fid);

fprintf('Wrote: weymouth_state_fcn.m, weymouth_output_fcn.m, weymouth_cost_fcn.m\n');
end
