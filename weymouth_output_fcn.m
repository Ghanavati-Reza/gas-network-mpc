function yk = weymouth_output_fcn(xk, uk, theta, Ts)
r1=xk(1); r2=xk(2); r3=xk(3);
phi = [1, r1^2, r2^2, r3^2, r1*r2, r1*r3, r2*r3];
yk = sqrt(max(zeros(1,3), phi * theta))';
end
