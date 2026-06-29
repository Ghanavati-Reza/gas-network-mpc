%% example.m — 20-node regional gas transmission network
% Run this first to verify the ODE model handles all pipe combinations
% (supply->junction, junction->compressor, compressor->junction, etc.)
% before running the parameterization scripts.
%
% Network has: 4 supplies | 7 junctions | 3 compressors | 6 deliveries
% Industrial deliveries (contract-critical): D2(11), D3(12), D4(17)

%% Load network definition
net = network_definition();
n   = net.n;
p   = net.p;
N   = net.N;
dx  = net.dx;
sg  = net.sg;
T   = net.T;
F   = net.F;
d   = net.d;

%% Time settings
tstart = 0;
tend   = 20 * 3600;   % 20 hours

%% Events
% [event_time, node_index, percentage_change]
% Event 1 (t=7h):  C2 ratio increases 15%  (node 9,  type 4 compressor)
% Event 2 (t=14h): D2 flow setpoint +20%   (node 11, type 3 delivery)
t_e = [7*3600  9  0.15;
       14*3600 11  0.20];

%% Run ODE solver
[t, x_est, junc] = ode_solver(tstart, tend, t_e, N, p, n, dx, sg, d, F, T);

%% Plot results
plot_results(n, p, N, junc, t, x_est)
