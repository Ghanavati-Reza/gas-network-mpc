function [t_out, P_del, ratio_hist, x_out] = run_open_loop(net, t_steps, ratios, verbose)
% RUN_OPEN_LOOP  Simulate the gas network with a piecewise-constant ratio schedule.
%
% Inputs
%   net     — struct from network_definition()
%   t_steps — [n_steps x 1] times at which a new ratio block starts [s]
%             First entry is the simulation start (usually 0).
%             The final segment runs from t_steps(end) to
%             t_steps(end) + (t_steps(end)-t_steps(end-1)).
%   ratios  — [n_steps x 3] compressor ratios [r_C1, r_C2, r_C3] in each block
%
% Outputs
%   t_out      — time vector (non-uniform, from ODE stepper)
%   P_del      — [length(t_out) x 3] delivery pressures at D2, D3, D4 [Pa]
%   ratio_hist — [length(t_out) x 3] zero-order-hold ratio profile
%   x_out      — full state matrix [length(t_out) x state_number]
%
% MPC I/O convention
%   Inputs  (u): compressor ratios  r1, r2, r3
%   Outputs (y): pressures at industrial delivery nodes  P_D2, P_D3, P_D4
%   The delivery MASS FLOWS are fixed boundary conditions in the ODE model.
%   Adequate delivery pressure guarantees the contracted flow is physically
%   deliverable; pressure < P_min signals a contract violation.

n_mat = net.n;          % local copy — modified per segment
p_net = net.p;
N     = net.N;
dx    = net.dx;
sg    = net.sg;
d     = net.d;
F     = net.F;
T     = net.T;

if nargin < 4, verbose = false; end
n_steps = length(t_steps);

%% Initialise state vector from network definition
x0 = init_states(n_mat, p_net, N);

%% Pre-compute delivery pressure state indices (once)
del_idx = delivery_pressure_indices(net);

%% ODE options
opts = odeset('RelTol', 1e-4, 'AbsTol', 1e-6, 'MaxStep', 300);

%% Simulate segment by segment
t_out      = [];
x_out      = [];
ratio_hist = [];

for seg = 1:n_steps
    % Apply ratio for this segment
    for c = 1:3
        n_mat(net.comp_nodes(c), 3) = ratios(seg, c);
    end

    t_start = t_steps(seg);
    if seg < n_steps
        t_end = t_steps(seg + 1);
    else
        dt_seg  = t_steps(end) - t_steps(end-1);
        t_end   = t_steps(end) + dt_seg;
    end

    if verbose
        elapsed_h = (t_start - t_steps(1)) / 3600;
        total_h   = (t_steps(end) - t_steps(1)) / 3600;
        fprintf('  Progress: %.0f h / %.0f h\n', elapsed_h, total_h);
    end

    [t_seg, Y_seg] = ode23s( ...
        @(t, y) ode_fun(t, y, N, p_net, n_mat, dx, sg, d, F, T), ...
        [t_start, t_end], x0, opts);

    x0  = Y_seg(end, :)';

    % Skip first row after the first segment to avoid duplicate timestamps
    % at segment boundaries (last point of seg k == first point of seg k+1).
    if isempty(t_out)
        rows = 1:length(t_seg);
    else
        rows = 2:length(t_seg);
    end

    t_out      = [t_out;      t_seg(rows)];                             %#ok<AGROW>
    x_out      = [x_out;      Y_seg(rows,:)];                           %#ok<AGROW>
    ratio_hist = [ratio_hist; repmat(ratios(seg,:), length(rows), 1)];  %#ok<AGROW>
end

%% Extract industrial delivery pressures
P_del = x_out(:, del_idx);

end

%% ── Local helpers ──────────────────────────────────────────────────────────

function x0 = init_states(n_mat, p_net, N)
% Replicate the initialisation logic from ode_solver, extended for compressors.
[row_n, ~] = size(n_mat);
[row_p, col_p] = size(p_net);

% Identify junction (type 2) and compressor (type 4) nodes
spec_nodes = [];
for i = 1:row_n
    if n_mat(i,2) == 2 || n_mat(i,2) == 4
        spec_nodes(end+1) = i; %#ok<AGROW>
    end
end
jun = length(spec_nodes);

% Count special endpoints across all pipes
c2 = 0;
for i = 1:row_p
    for j = 1:col_p
        for k = 1:jun
            if p_net(i,j) == spec_nodes(k)
                c2 = c2 + 1;
            end
        end
    end
end

state_number = 2*(sum(N) + row_p) - c2 + jun;
x0 = zeros(state_number, 1);

P_sup = max(n_mat(n_mat(:,2)==1, 3));   % highest supply pressure for init

c3 = 0;
for i = 1:row_p
    in_t  = n_mat(p_net(i,1), 2);
    out_t = n_mat(p_net(i,2), 2);

    % Pressure states
    if in_t == 1
        if out_t == 3
            x0(1+c3 : N(i)+1+c3) = n_mat(p_net(i,1), 3);
            c4 = N(i)+1;
        else  % junction or compressor
            x0(1+c3 : N(i)+c3)   = n_mat(p_net(i,1), 3);
            c4 = N(i);
        end
    else  % junction or compressor inlet
        if out_t == 3
            x0(1+c3 : N(i)+c3)   = 0.8 * P_sup;
            c4 = N(i);
        else
            x0(1+c3 : N(i)-1+c3) = 0.8 * P_sup;
            c4 = N(i)-1;
        end
    end

    % Mass-flow states
    if out_t == 3
        x0(c4+1+c3 : c4+N(i)+c3)   = 0;
        x0(c4+N(i)+1+c3)            = n_mat(p_net(i,2), 3);
    else
        x0(c4+1+c3 : c4+N(i)+1+c3) = 0;
    end

    c3 = c3 + c4 + N(i) + 1;
end

% Junction and compressor pressure states at end of vector
x0(c3+1 : state_number) = 0.8 * P_sup;
end


function idx = delivery_pressure_indices(net)
% Returns the column index in x_out for the last pressure state in each
% industrial delivery pipe (= pressure just upstream of the delivery node).
%
% For a pipe ending at a delivery (type 3) with a_1 junction/compressor
% endpoints on its inlet side:
%   pressure states = N(i)+1-a_1 states
%   last pressure state = pipe_offset + N(i)+1-a_1

n_mat = net.n;
p_net = net.p;
N     = net.N;

idx = zeros(1, 3);

for k = 1:3
    pipe_i = net.ind_del_pipes(k);

    % Sum states for all pipes before pipe_i
    offset = 0;
    for j = 1:pipe_i-1
        in_t  = n_mat(p_net(j,1), 2);
        out_t = n_mat(p_net(j,2), 2);
        a1    = (in_t==2||in_t==4) + (out_t==2||out_t==4);
        offset = offset + 2*(N(j)+1) - a1;
    end

    % Number of pressure states for pipe_i
    in_t  = n_mat(p_net(pipe_i,1), 2);
    out_t = n_mat(p_net(pipe_i,2), 2);
    a1    = (in_t==2||in_t==4) + (out_t==2||out_t==4);
    n_press = N(pipe_i)+1 - a1;

    idx(k) = offset + n_press;
end
end
