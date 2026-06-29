function plot_results(n,p,N,junc,t,x_est)
% node_type: 1: supply, 2: junction, 3: delivery, 4: compressor(ratio spec)
% junc contains indices of all junction AND compressor nodes (they each hold a pressure state)

[row_p,col_p] = size(p);
junc_size = max(size(junc));
c=0;

for i = 1:row_p
    inlet_type  = n(p(i,1),2);
    outlet_type = n(p(i,2),2);
    % a = number of junction/compressor endpoints (each removes one pipe-local pressure state)
    a = (inlet_type==2 || inlet_type==4) + (outlet_type==2 || outlet_type==4);

figure(i)
subplot(2,1,1)
plot(t,x_est(:,(1+c):((N(i)+1)-a)+c))
str1 = sprintf('Pressure for inner nodes and nodes of pipe %g (except for junctions/compressors)', i);
title(str1)
xlabel('t (s)')
ylabel('Pressure (Pa)')
subplot(2,1,2)
plot(t,x_est(:,(N(i)+2-a+c):(2*(N(i)+1)-a)+c))
str2 = sprintf('Mass Flow Rate for inner nodes and nodes of pipe %g', i);
title(str2)
c=c+2*(N(i)+1)-a;
xlabel('t (s)')
ylabel('Mass flow rate (kg/s)')
end

% Plot junction and compressor suction pressures
figure(i+1)
hold on
str = {};
for j = 1:junc_size
    plot(t,x_est(:,c+j))
    node_index = junc(j);
    node_type  = n(node_index,2);
    if node_type == 4
        ratio = n(node_index,3);
        str{j} = sprintf('Compressor Node %g (ratio=%.2f) suction pressure', node_index, ratio);
    else
        str{j} = sprintf('Junction Node %g pressure', node_index);
    end
end
xlabel('t (s)')
ylabel('Pressure (Pa)')
title('Junction and Compressor Suction Pressures')
legend(str)
hold off

end
