function xk1 = weymouth_state_fcn(xk, uk, theta, Ts)
r_min = [1.050000; 1.050000; 1.050000];
r_max = [1.600000; 1.550000; 1.500000];
xk1 = min(max(xk + uk*Ts, r_min), r_max);
end
