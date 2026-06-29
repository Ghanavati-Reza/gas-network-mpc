function idx = get_delivery_indices(net)
% Returns state-vector column indices for the last pressure state in each
% industrial delivery pipe (same logic as delivery_pressure_indices in run_open_loop).
n_mat = net.n;
p_net = net.p;
N     = net.N;

idx = zeros(1, 3);
for k = 1:3
    pipe_i = net.ind_del_pipes(k);
    offset = 0;
    for j = 1:pipe_i-1
        in_t  = n_mat(p_net(j,1), 2);
        out_t = n_mat(p_net(j,2), 2);
        a1    = (in_t==2||in_t==4) + (out_t==2||out_t==4);
        offset = offset + 2*(N(j)+1) - a1;
    end
    in_t  = n_mat(p_net(pipe_i,1), 2);
    out_t = n_mat(p_net(pipe_i,2), 2);
    a1    = (in_t==2||in_t==4) + (out_t==2||out_t==4);
    idx(k) = offset + N(pipe_i)+1 - a1;
end
end
