function dydt = ode_fun(t,y,N,p,n,dx,sg,d,F,T)
%% Defining ODE equations
% node_type: 1: supply(pressure spec), 2: junction, 3: delivery(mass flow rate spec), 4: compressor(pressure ratio spec)

A = pi*d^2/4; % m^2
R = 8.314; % J/mol.K
v = 0.1; % time constant will be used in ode equation of junctions

[row_n,col_n] = size(n);
[row_p,col_p] = size(p);

junc_indexes = [];
comp_indexes = [];
c_1j = 1;
c_1c = 1;
for i = 1:row_n
    if n(i,2) == 2
        junc_indexes(c_1j) = i;
        c_1j = c_1j+1;
    elseif n(i,2) == 4
        comp_indexes(c_1c) = i;
        c_1c = c_1c+1;
    end
end

length_junc = 0;
length_comp = 0;
if ~isempty(junc_indexes)
    length_junc = max(size(junc_indexes));
    juncs_data = [junc_indexes' zeros(length_junc,2)];
end
if ~isempty(comp_indexes)
    length_comp = max(size(comp_indexes));
    comp_data = [comp_indexes' zeros(length_comp,2)];
end

%% Calculating number of states
% a_1 = number of junction/compressor endpoints for each pipe (reduces pipe-local pressure states)

c_2 = 0;
for i = 1:row_p
    for j = 1:col_p
        for k = 1:length_junc
            if p(i,j) == junc_indexes(k)
                c_2 = c_2+1;
            end
        end
        for k = 1:length_comp
            if p(i,j) == comp_indexes(k)
                c_2 = c_2+1;
            end
        end
    end
end

state_number = 2*(sum(N)+row_p)-c_2+length_junc+length_comp;

%% Calculate C^2 = 1000 * z * R * T / Mw; C unit(m/s)
% for gas in pipeline we have C^2 = p/density
c_3 = 0;
c_4 = 0;
for i = 1:row_p
    % a_1 = number of junction or compressor endpoints
    a_1 = (n(p(i,1),2)==2 || n(p(i,1),2)==4) + (n(p(i,2),2)==2 || n(p(i,2),2)==4);
    for j = 1:N(i)+1-a_1
        P = y(j+c_3);
        tc2 = 169 + 314 * sg;
        tc = (273.15 + ((tc2) - 459.67 - 32)/1.8);
        pc2 = 708.75 - 57.5 * sg;
        pc = ((pc2)*1e5/14.5037738);
        Z = 1 + (P / pc) * (0.257 - 0.533 / (T / tc));
        Mw = sg*28.969;
        C2(j+c_4,1) = 1000*Z*R*T/Mw;
    end
    c_3 = c_3+j+(N(i)+1);
    c_4 = c_4+j;
end
% C2 for junction pressure states
for i = 1:length_junc
    P = y(i+c_3);
    juncs_data(i,3) = i+c_3;
    tc2 = 169 + 314 * sg;
    tc = (273.15 + ((tc2) - 459.67 - 32)/1.8);
    pc2 = 708.75 - 57.5 * sg;
    pc = ((pc2)*1e5/14.5037738);
    Z = 1 + (P / pc) * (0.257 - 0.533 / (T / tc));
    Mw = sg*28.969;
    C2(i+c_4,1) = 1000*Z*R*T/Mw;
end
% C2 for compressor inlet pressure states (stored after junction states)
for i = 1:length_comp
    P = y(i+c_3+length_junc);
    comp_data(i,3) = i+c_3+length_junc;
    tc2 = 169 + 314 * sg;
    tc = (273.15 + ((tc2) - 459.67 - 32)/1.8);
    pc2 = 708.75 - 57.5 * sg;
    pc = ((pc2)*1e5/14.5037738);
    Z = 1 + (P / pc) * (0.257 - 0.533 / (T / tc));
    Mw = sg*28.969;
    C2(i+c_4+length_junc,1) = 1000*Z*R*T/Mw;
end

%% Define dydt for all states except junction/compressor pressure states
% Pipe cases based on (inlet_type, outlet_type):
%   supply(1)->junction(2): a_1=1  |  supply(1)->delivery(3): a_1=0
%   junction(2)->junction(2): a_1=2 |  junction(2)->delivery(3): a_1=1
%   supply(1)->compressor(4): a_1=1  |  junction(2)->compressor(4): a_1=2
%   compressor(4)->junction(2): a_1=2 |  compressor(4)->delivery(3): a_1=1
%   compressor(4)->compressor(4): a_1=2
dydt = zeros(state_number,1);

c_5 = 0;
c_6 = 0;
for i = 1:row_p
      if n(p(i,1),2) == 1 && n(p(i,2),2) == 2
            a_1 = 1;
          for j = (1+c_5):((N(i)+1)-a_1+c_5)
            if j == 1+c_5
                dydt(j,1) = 0;
            elseif j == 2+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j-a_1)-y(N(i)+j-a_1));
            elseif j == N(i)+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j-a_1)-y(N(i)+j-a_1));
                for k = 1:length_junc
                        if n(p(i,2),1) == juncs_data(k,1)
                            juncs_data(k,2) = juncs_data(k,2)+y(N(i)+1+j-a_1);
                            P_j = y(juncs_data(k,3));
                        end
                end
            else
              dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j-a_1)-y(N(i)+j-a_1));
            end
          end
         for j = (c_5+(N(i)+2)-a_1):(c_5+(2*(N(i)+1))-a_1)
            if j == N(i)+2-a_1+c_5
              y(j-N(i)-1+a_1)=n(p(i,1),3);
              dydt(j,1) = (-A*(y(j-N(i)+a_1)-y(j-N(i)-1+a_1))/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/((y(j-N(i)-1+a_1)))));
            elseif j == N(i)+3-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)+a_1)-y(j-N(i)-2+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-N(i)-1+a_1))));
            elseif j == 2*(N(i)+1)-1-a_1+c_5
              dydt(j,1) = (-A*(P_j-y(j-(N(i)+2)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+1)+a_1))));
            elseif j == 2*(N(i)+1)-a_1+c_5
              dydt(j,1) = (-A*(P_j-y(j-(N(i)+2)+a_1))/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(P_j)));
            else
              dydt(j,1) = (-A*(y(j-N(i)+a_1)-y(j-(N(i)+2)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+1)+a_1))));
            end
        end
      elseif n(p(i,1),2) == 1 && n(p(i,2),2)==3
        a_1 = 0;
          for j = (1+c_5):((N(i)+1)-a_1+c_5)
            if j == 1+c_5
                    dydt(j,1) = 0;
            elseif j == 2+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j-a_1)-y(N(i)+j-a_1));
            elseif j == N(i)+c_5
                y(N(i)+2+j-a_1) = n(p(i,2),3);
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j-a_1)-y(N(i)+j-a_1));
            elseif j == N(i)+1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(A*dx(i)))*(y(N(i)+1+j-a_1)-y(N(i)+j-a_1));
            else
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j-a_1)-y(N(i)+j-a_1));
            end
          end
         for j = (c_5+(N(i)+2)-a_1):(c_5+(2*(N(i)+1))-a_1)
            if j == N(i)+2-a_1+c_5
              y(j-N(i)-1+a_1) = n(p(i,1),3);
              dydt(j,1) = (-A*(y(j-N(i)+a_1)-y(j-N(i)-1+a_1))/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/((y(j-N(i)-1+a_1)))));
            elseif j == N(i)+3-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)+a_1)-y(j-N(i)-2+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-N(i)-1+a_1))));
            elseif j == 2*(N(i)+1)-1-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)+a_1)-y(j-(N(i)+2)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+1)+a_1))));
            elseif j == 2*(N(i)+1)-a_1+c_5
              dydt(j,1) = 0;
            else
              dydt(j,1) = (-A*(y(j-N(i)+a_1)-y(j-(N(i)+2)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+1)+a_1))));
            end
        end
      elseif n(p(i,1),2) == 2 && n(p(i,2),2) == 2
        a_1=2;
        for j = (1+c_5):((N(i)+1)-a_1+c_5)
            if j == 1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
                for k=1:length_junc
                        if n(p(i,1),1) == juncs_data(k,1)
                            juncs_data(k,2) = juncs_data(k,2)-y(N(i)+1+j-a_1);
                            P_j1 = y(juncs_data(k,3));
                        end
                end
            elseif j == N(i)-1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
                for k = 1:length_junc
                        if n(p(i,2),1) == juncs_data(k,1)
                            juncs_data(k,2) = juncs_data(k,2)+y(N(i)+3+j-a_1);
                            P_j2 = y(juncs_data(k,3));
                        end
                end
            else
              dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
            end
         end
         for j = (c_5+(N(i)+2)-a_1):(c_5+(2*(N(i)+1))-a_1)
            if j == N(i)+2-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-P_j1)/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/((P_j1))));
            elseif j == N(i)+3-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-P_j1)/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1))+a_1)/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-N(i)-2+a_1))));
            elseif j == 2*(N(i)+1)-1-a_1+c_5
              dydt(j,1) = (-A*(P_j2-y(j-(N(i)+3)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+2)+a_1))));
            elseif j == 2*(N(i)+1)-a_1+c_5
              dydt(j,1) = (-A*(P_j2-y(j-(N(i)+3)+a_1))/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(P_j2)));
            else
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-y(j-(N(i)+3)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+2)+a_1))));
            end
        end
      elseif n(p(i,1),2)==2 && n(p(i,2),2)==3
        a_1 = 1;
        for j = (1+c_5):((N(i)+1)-a_1+c_5)
            if j == 1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
                for k = 1:length_junc
                        if n(p(i,1),1) == juncs_data(k,1)
                            juncs_data(k,2) = juncs_data(k,2)-y(N(i)+1+j-a_1);
                            P_jj = y(juncs_data(k,3));
                        end
                end
            elseif j == N(i)-a_1+c_5
                y(N(i)+2+j) = n(p(i,2),3);
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j)-y(N(i)+j));
            elseif j == N(i)+1-a_1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(A*dx(i)))*(y(N(i)+1+j)-y(N(i)+j));
            else
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j)-y(N(i)+j));
            end
        end
         for j = (c_5+(N(i)+2)-a_1):(c_5+(2*(N(i)+1))-a_1)
            if j == N(i)+2-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i))-P_jj)/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/((P_jj))));
            elseif j == N(i)+3-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i))-P_jj)/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-N(i)-1))));
            elseif j == 2*(N(i)+1)-1-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i))-y(j-(N(i)+2)))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+1)))));
            elseif j == 2*(N(i)+1)-a_1+c_5
              dydt(j,1) = 0;
            else
              dydt(j,1) = (-A*(y(j-N(i))-y(j-(N(i)+2)))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+1)))));
            end
        end

      %% --- Compressor node cases ---

      elseif n(p(i,1),2) == 1 && n(p(i,2),2) == 4
        % supply -> compressor: pipe outlet sees compressor suction pressure
        a_1 = 1;
          for j = (1+c_5):((N(i)+1)-a_1+c_5)
            if j == 1+c_5
                dydt(j,1) = 0;
            elseif j == N(i)+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j-a_1)-y(N(i)+j-a_1));
                for k = 1:length_comp
                    if n(p(i,2),1) == comp_data(k,1)
                        comp_data(k,2) = comp_data(k,2)+y(N(i)+1+j-a_1);
                        P_j = y(comp_data(k,3)); % compressor suction pressure
                    end
                end
            else
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j-a_1)-y(N(i)+j-a_1));
            end
          end
          for j = (c_5+(N(i)+2)-a_1):(c_5+(2*(N(i)+1))-a_1)
            if j == N(i)+2-a_1+c_5
              y(j-N(i)-1+a_1)=n(p(i,1),3);
              dydt(j,1) = (-A*(y(j-N(i)+a_1)-y(j-N(i)-1+a_1))/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/((y(j-N(i)-1+a_1)))));
            elseif j == N(i)+3-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)+a_1)-y(j-N(i)-2+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-N(i)-1+a_1))));
            elseif j == 2*(N(i)+1)-1-a_1+c_5
              dydt(j,1) = (-A*(P_j-y(j-(N(i)+2)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+1)+a_1))));
            elseif j == 2*(N(i)+1)-a_1+c_5
              dydt(j,1) = (-A*(P_j-y(j-(N(i)+2)+a_1))/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(P_j)));
            else
              dydt(j,1) = (-A*(y(j-N(i)+a_1)-y(j-(N(i)+2)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+1)+a_1))));
            end
          end

      elseif n(p(i,1),2) == 2 && n(p(i,2),2) == 4
        % junction -> compressor: inlet junction loses flow, outlet sees compressor suction pressure
        a_1 = 2;
        for j = (1+c_5):((N(i)+1)-a_1+c_5)
            if j == 1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
                for k = 1:length_junc
                    if n(p(i,1),1) == juncs_data(k,1)
                        juncs_data(k,2) = juncs_data(k,2)-y(N(i)+1+j-a_1);
                        P_j1 = y(juncs_data(k,3));
                    end
                end
            elseif j == N(i)-1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
                for k = 1:length_comp
                    if n(p(i,2),1) == comp_data(k,1)
                        comp_data(k,2) = comp_data(k,2)+y(N(i)+3+j-a_1);
                        P_j2 = y(comp_data(k,3)); % compressor suction pressure
                    end
                end
            else
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
            end
        end
        for j = (c_5+(N(i)+2)-a_1):(c_5+(2*(N(i)+1))-a_1)
            if j == N(i)+2-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-P_j1)/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/((P_j1))));
            elseif j == N(i)+3-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-P_j1)/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1))+a_1)/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-N(i)-2+a_1))));
            elseif j == 2*(N(i)+1)-1-a_1+c_5
              dydt(j,1) = (-A*(P_j2-y(j-(N(i)+3)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+2)+a_1))));
            elseif j == 2*(N(i)+1)-a_1+c_5
              dydt(j,1) = (-A*(P_j2-y(j-(N(i)+3)+a_1))/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(P_j2)));
            else
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-y(j-(N(i)+3)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+2)+a_1))));
            end
        end

      elseif n(p(i,1),2) == 4 && n(p(i,2),2) == 2
        % compressor -> junction: pipe inlet sees compressor discharge (ratio * P_suction)
        a_1 = 2;
        for j = (1+c_5):((N(i)+1)-a_1+c_5)
            if j == 1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
                for k = 1:length_comp
                    if n(p(i,1),1) == comp_data(k,1)
                        comp_data(k,2) = comp_data(k,2)-y(N(i)+1+j-a_1);
                        % discharge pressure = ratio * suction pressure
                        P_j1 = n(p(i,1),3) * y(comp_data(k,3));
                    end
                end
            elseif j == N(i)-1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
                for k = 1:length_junc
                    if n(p(i,2),1) == juncs_data(k,1)
                        juncs_data(k,2) = juncs_data(k,2)+y(N(i)+3+j-a_1);
                        P_j2 = y(juncs_data(k,3));
                    end
                end
            else
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
            end
        end
        for j = (c_5+(N(i)+2)-a_1):(c_5+(2*(N(i)+1))-a_1)
            if j == N(i)+2-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-P_j1)/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/((P_j1))));
            elseif j == N(i)+3-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-P_j1)/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1))+a_1)/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-N(i)-2+a_1))));
            elseif j == 2*(N(i)+1)-1-a_1+c_5
              dydt(j,1) = (-A*(P_j2-y(j-(N(i)+3)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+2)+a_1))));
            elseif j == 2*(N(i)+1)-a_1+c_5
              dydt(j,1) = (-A*(P_j2-y(j-(N(i)+3)+a_1))/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(P_j2)));
            else
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-y(j-(N(i)+3)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+2)+a_1))));
            end
        end

      elseif n(p(i,1),2) == 4 && n(p(i,2),2) == 3
        % compressor -> delivery: pipe inlet sees compressor discharge (ratio * P_suction)
        a_1 = 1;
        for j = (1+c_5):((N(i)+1)-a_1+c_5)
            if j == 1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
                for k = 1:length_comp
                    if n(p(i,1),1) == comp_data(k,1)
                        comp_data(k,2) = comp_data(k,2)-y(N(i)+1+j-a_1);
                        % discharge pressure = ratio * suction pressure
                        P_jj = n(p(i,1),3) * y(comp_data(k,3));
                    end
                end
            elseif j == N(i)-a_1+c_5
                y(N(i)+2+j) = n(p(i,2),3);
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j)-y(N(i)+j));
            elseif j == N(i)+1-a_1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(A*dx(i)))*(y(N(i)+1+j)-y(N(i)+j));
            else
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+2+j)-y(N(i)+j));
            end
        end
        for j = (c_5+(N(i)+2)-a_1):(c_5+(2*(N(i)+1))-a_1)
            if j == N(i)+2-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i))-P_jj)/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/((P_jj))));
            elseif j == N(i)+3-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i))-P_jj)/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-N(i)-1))));
            elseif j == 2*(N(i)+1)-1-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i))-y(j-(N(i)+2)))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+1)))));
            elseif j == 2*(N(i)+1)-a_1+c_5
              dydt(j,1) = 0;
            else
              dydt(j,1) = (-A*(y(j-N(i))-y(j-(N(i)+2)))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+1)))));
            end
        end

      elseif n(p(i,1),2) == 4 && n(p(i,2),2) == 4
        % compressor -> compressor
        a_1 = 2;
        for j = (1+c_5):((N(i)+1)-a_1+c_5)
            if j == 1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
                for k = 1:length_comp
                    if n(p(i,1),1) == comp_data(k,1)
                        comp_data(k,2) = comp_data(k,2)-y(N(i)+1+j-a_1);
                        P_j1 = n(p(i,1),3) * y(comp_data(k,3));
                    end
                end
            elseif j == N(i)-1+c_5
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
                for k = 1:length_comp
                    if n(p(i,2),1) == comp_data(k,1)
                        comp_data(k,2) = comp_data(k,2)+y(N(i)+3+j-a_1);
                        P_j2 = y(comp_data(k,3));
                    end
                end
            else
                dydt(j,1) = (-(C2(j-c_6))/(2*A*dx(i)))*(y(N(i)+3+j-a_1)-y(N(i)+1+j-a_1));
            end
        end
        for j = (c_5+(N(i)+2)-a_1):(c_5+(2*(N(i)+1))-a_1)
            if j == N(i)+2-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-P_j1)/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/((P_j1))));
            elseif j == N(i)+3-a_1+c_5
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-P_j1)/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1))+a_1)/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-N(i)-2+a_1))));
            elseif j == 2*(N(i)+1)-1-a_1+c_5
              dydt(j,1) = (-A*(P_j2-y(j-(N(i)+3)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+2)+a_1))));
            elseif j == 2*(N(i)+1)-a_1+c_5
              dydt(j,1) = (-A*(P_j2-y(j-(N(i)+3)+a_1))/(dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(P_j2)));
            else
              dydt(j,1) = (-A*(y(j-N(i)-1+a_1)-y(j-(N(i)+3)+a_1))/(2*dx(i)))-((F*(C2(j-c_6-(N(i)+1)+a_1))/(2*(A)*d))*(((y(j))*abs((y(j))))/(y(j-(N(i)+2)+a_1))));
            end
        end

      end

    c_5 = j;
    c_6 = c_6+N(i)+1;
end

%% Define dydt for junction pressure states
if ~isempty(junc_indexes)
    for i = 1:length_junc
        dydt(juncs_data(i,3)) = (C2(c_4+i)/v)*(juncs_data(i,2));
    end
end

%% Define dydt for compressor inlet pressure states
% Same mass-flow ODE as junctions; discharge pressure = ratio * P_suction (algebraic)
if ~isempty(comp_indexes)
    for i = 1:length_comp
        dydt(comp_data(i,3)) = (C2(c_4+length_junc+i)/v)*(comp_data(i,2));
    end
end

end
