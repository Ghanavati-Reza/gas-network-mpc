function net = network_definition()
% Regional gas transmission network — 20 nodes
% 4 supplies | 7 junctions | 3 compressor stations | 6 deliveries (3 industrial, 3 residential)
%
% Topology (trunk line S1-J1-J2-C1-J3-J4-C2-J5 with lateral C3 branch):
%
%  S1(1)--[p1]--J1(2)--[p3]--J2(4)--[p4]--C1(5)--[p5]--J3(6)--[p6]--D1(7)
%                |                                         |
%               [p8]                                      [p7]
%                |                                         |
%               D6(20)                             J4(8)--[p9]--C2(9)--[p10]--J5(10)
%                                                   |                          |
%           S2(3)--[p2]--J2(4)                    [p15]                [p11]--D2(11) *
%                                                   |                  [p12]--D3(12) *
%                                            J6(14)--[p16]--C3(15)--[p17]--J7(16)
%                                           /                                  |
%                                    S3(13)[p13]                        [p18]--D4(17) *
%                                    S4(19)[p14]                        [p19]--D5(18)
%
%   * = industrial delivery (contract-critical, controlled by MPC)

%% Node matrix: [node_index, node_type, spec_value]
%   type 1: supply    (spec = supply pressure [Pa])
%   type 2: junction
%   type 3: delivery  (spec = contracted mass flow [kg/s])
%   type 4: compressor(spec = pressure ratio r, P_discharge = r * P_suction)
net.n = [
     1,  1, 12.0e6;   % S1  — main production field        (12 MPa)
     2,  2, 0;         % J1  — first main junction
     3,  1, 11.0e6;   % S2  — secondary supply field       (11 MPa)
     4,  2, 0;         % J2  — junction before C1
     5,  4, 1.30;     % C1  — trunk compressor station 1   (ratio 1.30)
     6,  2, 0;         % J3  — distribution junction after C1
     7,  3, 200;       % D1  — residential delivery 1       (200 kg/s)
     8,  2, 0;         % J4  — mid-trunk junction
     9,  4, 1.25;     % C2  — trunk compressor station 2   (ratio 1.25)
    10,  2, 0;         % J5  — junction after C2
    11,  3, 180;       % D2  — INDUSTRIAL delivery          (180 kg/s)
    12,  3, 150;       % D3  — INDUSTRIAL delivery          (150 kg/s)
    13,  1, 10.5e6;   % S3  — import terminal              (10.5 MPa)
    14,  2, 0;         % J6  — lateral junction
    15,  4, 1.20;     % C3  — lateral compressor station   (ratio 1.20)
    16,  2, 0;         % J7  — junction after C3
    17,  3, 130;       % D4  — INDUSTRIAL delivery          (130 kg/s)
    18,  3, 100;       % D5  — residential delivery 2       (100 kg/s)
    19,  1, 10.0e6;   % S4  — distributed source           (10 MPa)
    20,  3,  80;       % D6  — residential delivery 3       ( 80 kg/s)
];

%% Pipe matrix: [inlet_node, outlet_node]
net.p = [
     1,  2;   % p1:  S1  -> J1   main supply line            (50 km)
     3,  4;   % p2:  S2  -> J2   secondary supply line       (30 km)
     2,  4;   % p3:  J1  -> J2   trunk segment               (80 km)
     4,  5;   % p4:  J2  -> C1   C1 suction segment          (20 km)
     5,  6;   % p5:  C1  -> J3   C1 discharge segment        (20 km)
     6,  7;   % p6:  J3  -> D1   residential branch          (40 km)
     6,  8;   % p7:  J3  -> J4   trunk continues             (80 km)
     2, 20;   % p8:  J1  -> D6   nearby residential          (40 km)
     8,  9;   % p9:  J4  -> C2   C2 suction segment          (20 km)
     9, 10;   % p10: C2  -> J5   C2 discharge segment        (20 km)
    10, 11;   % p11: J5  -> D2   INDUSTRIAL delivery 1       (50 km)
    10, 12;   % p12: J5  -> D3   INDUSTRIAL delivery 2       (60 km)
    13, 14;   % p13: S3  -> J6   import terminal line        (40 km)
    19, 14;   % p14: S4  -> J6   distributed source line     (30 km)
     8, 14;   % p15: J4  -> J6   lateral trunk link          (70 km)
    14, 15;   % p16: J6  -> C3   C3 suction segment          (20 km)
    15, 16;   % p17: C3  -> J7   C3 discharge segment        (20 km)
    16, 17;   % p18: J7  -> D4   INDUSTRIAL delivery 3       (50 km)
    16, 18;   % p19: J7  -> D5   residential delivery        (45 km)
];

%% Pipe discretisation
net.L  = [50;30;80;20;20;40;80;40;20;20;50;60;40;30;70;20;20;50;45] * 1e3; % [m]
net.N  = [ 5; 3; 8; 3; 3; 4; 8; 4; 3; 3; 5; 6; 4; 3; 7; 3; 3; 5; 5];
net.dx = net.L ./ net.N;

%% Gas / pipe properties (uniform across network)
net.sg = 0.6;       % specific gravity of natural gas
net.T  = 300;       % temperature [K]
net.F  = 0.0108;    % Darcy-Weisbach friction factor
net.d  = 1.0668;    % pipe inner diameter [m]

%% Convenience index sets
net.comp_nodes      = [5,  9, 15];    % C1, C2, C3 node indices
net.supply_nodes    = [1,  3, 13, 19];
net.industrial_del  = [11, 12, 17];   % D2, D3, D4 — contract-critical
net.residential_del = [7,  18, 20];   % D1, D5, D6

% Pipe indices whose OUTLET is an industrial delivery node
net.ind_del_pipes   = [11, 12, 18];   % p11->D2, p12->D3, p18->D4

%% Operating bounds for compressor ratios
net.ratio_nom = [1.30; 1.25; 1.20];          % nominal ratios [C1, C2, C3]
net.ratio_min = [1.05; 1.05; 1.05];          % physical minimum
net.ratio_max = [1.60; 1.55; 1.50];          % physical maximum
net.ratio_rate = 0.07 / 60;                  % max ratio change per second (~7%/min ramp)

%% Contract minimum delivery pressure [Pa]
% If pressure at industrial delivery node < P_min, contracted flow cannot be sustained.
net.P_min = 10.5e6;  % 10.5 MPa — tighter industrial contract minimum

end
