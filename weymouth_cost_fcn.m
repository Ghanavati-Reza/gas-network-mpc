function J = weymouth_cost_fcn(X,U,e,data,theta,Ts)
P_min = 5.000000e+06;
w_soft = 1e10;
J = 0;
p = data.PredictionHorizon;
for k = 1:p
  xk = X(k,:)';
  yk = weymouth_output_fcn(xk, [], theta, Ts);
  viol = max(0, P_min - yk);
  J = J + w_soft * sum(viol.^2);
end
end
