%% export_network_schematic.m
% Publication-quality schematic of the 20-node gas transmission network.
% Saves: fig0_network_schematic.png

clear; clc;

%% ── Style ────────────────────────────────────────────────────────────────
c_navy   = [13,  43,  69]  / 255;
c_blue   = [26,  95, 138]  / 255;
c_green  = [39, 174,  96]  / 255;
c_steel  = [86, 101, 115]  / 255;
c_orange = [230, 126,  34]  / 255;
c_red    = [192,  57,  43]  / 255;
c_white  = [1 1 1];

font     = 'Arial';
dpi      = 300;

%% ── Node coordinates (x, y) in data units ────────────────────────────────
% Layout matches network topology:
%   x increases left→right, y increases bottom→top (standard axes)
%
%  Row 1 (y=9): S1 J1 J2 C1 J3 D1
%  Row 2 (y=6): D6    J4 C2 J5 D2
%  Row 3 (y=3): S3 S4 J6 C3 J7 D4 D5 D3

pos = zeros(20, 2);  % pos(n,:) = [x, y] for node n
%        node   x     y
pos( 1,:) = [ 1,   9];   % S1
pos( 2,:) = [ 3,   9];   % J1
pos( 3,:) = [ 1,   7];   % S2
pos( 4,:) = [ 5,   9];   % J2
pos( 5,:) = [ 7,   9];   % C1
pos( 6,:) = [ 9,   9];   % J3
pos( 7,:) = [11,   9];   % D1
pos( 8,:) = [ 9,   6];   % J4
pos( 9,:) = [11,   6];   % C2
pos(10,:) = [13,   6];   % J5
pos(11,:) = [15,   7];   % D2
pos(12,:) = [15,   5];   % D3
pos(13,:) = [ 1,   3];   % S3
pos(14,:) = [ 4,   3];   % J6
pos(15,:) = [ 6,   3];   % C3
pos(16,:) = [ 8,   3];   % J7
pos(17,:) = [10,   4];   % D4
pos(18,:) = [10,   2];   % D5
pos(19,:) = [ 1,   1.5]; % S4
pos(20,:) = [ 3,   6];   % D6

%% ── Pipe connectivity [inlet, outlet] ───────────────────────────────────
pipes = [
     1,  2;   % p1
     3,  4;   % p2
     2,  4;   % p3
     4,  5;   % p4
     5,  6;   % p5
     6,  7;   % p6
     6,  8;   % p7
     2, 20;   % p8
     8,  9;   % p9
     9, 10;   % p10
    10, 11;   % p11
    10, 12;   % p12
    13, 14;   % p13
    19, 14;   % p14
     8, 14;   % p15
    14, 15;   % p16
    15, 16;   % p17
    16, 17;   % p18
    16, 18;   % p19
];

pipe_len = [50;30;80;20;20;40;80;40;20;20;50;60;40;30;70;20;20;50;45];
comp_pipes = [5, 10, 17];  % p5, p10, p17 are compressor discharge pipes

%% ── Figure ───────────────────────────────────────────────────────────────
fig = figure('Units','inches','Position',[0.5 0.5 11 6.5], ...
    'Color','w','PaperPositionMode','auto');
ax = axes('Position',[0.01 0.10 0.98 0.84]);
hold on; axis off;
xlim([-0.5 16.5]); ylim([0.5 10.5]);

%% ── Draw pipes ───────────────────────────────────────────────────────────
for p = 1:size(pipes,1)
    n1 = pipes(p,1);  n2 = pipes(p,2);
    x1 = pos(n1,1);   y1 = pos(n1,2);
    x2 = pos(n2,1);   y2 = pos(n2,2);
    dx = x2-x1; dy = y2-y1; L = hypot(dx,dy);

    % shrink slightly so arrow tip doesn't overlap node circle
    shrink = 0.28;
    xp1 = x1 + shrink*dx/L;
    yp1 = y1 + shrink*dy/L;
    xp2 = x2 - shrink*dx/L;
    yp2 = y2 - shrink*dy/L;

    if ismember(p, comp_pipes)
        col = c_blue; lw = 2.2;
    else
        col = c_steel; lw = 1.6;
    end

    annotation('arrow', ...
        'X', ax.Position(1) + [xp1-ax.XLim(1), xp2-ax.XLim(1)] / diff(ax.XLim) * ax.Position(3), ...
        'Y', ax.Position(2) + [yp1-ax.YLim(1), yp2-ax.YLim(1)] / diff(ax.YLim) * ax.Position(4), ...
        'Color', col, 'LineWidth', lw, 'HeadWidth', 7, 'HeadLength', 6);

    % pipe label at midpoint
    xm = (x1+x2)/2;  ym = (y1+y2)/2;
    % slight perpendicular offset
    perp_x = -dy/L * 0.18;
    perp_y =  dx/L * 0.18;
    text(xm+perp_x, ym+perp_y, sprintf('p%d\n%dkm', p, pipe_len(p)), ...
        'FontName', font, 'FontSize', 6, 'Color', [0.55 0.55 0.55], ...
        'HorizontalAlignment','center','VerticalAlignment','middle');
end

%% ── Draw nodes ───────────────────────────────────────────────────────────
r_circle = 0.22;  % circle radius in data units

node_type  = zeros(20,1);  % 1=supply 2=junction 3=comp 4=res-del 5=ind-del
node_type([1,3,13,19])   = 1;  % supply
node_type([2,4,6,8,10,14,16]) = 2;  % junction
node_type([5,9,15])      = 3;  % compressor
node_type([7,18,20])     = 4;  % residential delivery
node_type([11,12,17])    = 5;  % industrial delivery

node_colors = [c_green; c_steel; c_navy; c_orange; c_red];
edge_colors = [c_green*0.7; c_steel*0.7; c_blue; c_orange*0.8; c_red*0.7];

node_labels = {'S1','J1','S2','J2','C1','J3','D1','J4','C2','J5', ...
               'D2','D3','S3','J6','C3','J7','D4','D5','S4','D6'};
node_sub    = {'12 MPa','(2)','11 MPa','(4)','r=1.30','(6)','200 kg/s', ...
               '(8)','r=1.25','(10)','180 kg/s','150 kg/s','10.5 MPa', ...
               '(14)','r=1.20','(16)','130 kg/s','100 kg/s','10 MPa','80 kg/s'};

for n = 1:20
    x = pos(n,1);  y = pos(n,2);
    t = node_type(n);
    fc = node_colors(t,:);
    ec = edge_colors(t,:);
    lw_node = 1.5;
    if t == 5, lw_node = 2.5; end  % thicker border for industrial

    if t == 3
        % Diamond for compressors
        d = r_circle * 1.15;
        patch([x, x+d, x, x-d], [y+d, y, y-d, y], fc, ...
            'EdgeColor', c_blue, 'LineWidth', 2);
    else
        th = linspace(0, 2*pi, 60);
        patch(x + r_circle*cos(th), y + r_circle*sin(th), fc, ...
            'EdgeColor', ec, 'LineWidth', lw_node);
    end

    % Label inside node
    text(x, y+0.04, node_labels{n}, ...
        'FontName', font, 'FontSize', 8, 'FontWeight', 'bold', ...
        'Color', c_white, 'HorizontalAlignment','center','VerticalAlignment','middle');

    % Sub-label below node
    offset_y = -0.38;
    if t == 5, offset_y = -0.42; end  % industrial nodes slightly lower for ★
    extra = '';
    if t == 5, extra = ' ★'; end
    text(x, y+offset_y, [node_sub{n}, extra], ...
        'FontName', font, 'FontSize', 7, 'Color', fc*0.75, ...
        'HorizontalAlignment','center','VerticalAlignment','top');

    % Node index
    text(x, y-0.16, sprintf('(%d)', n), ...
        'FontName', font, 'FontSize', 6, 'Color', c_white*0.85, ...
        'HorizontalAlignment','center','VerticalAlignment','middle');
end

%% ── Title ────────────────────────────────────────────────────────────────
title({'\bf20-Node Regional Gas Transmission Network', ...
    '4 supplies | 7 junctions | 3 compressor stations | 6 deliveries (3 industrial ★, 3 residential)'}, ...
    'FontName', font, 'FontSize', 10, 'Color', c_navy);

%% ── Legend ───────────────────────────────────────────────────────────────
lx = 0.08;  ly = 0.035;  ldy = 0;  lsep = 0.17;
leg_items = {
    c_green,  'Supply node';
    c_steel,  'Junction';
    c_navy,   'Compressor station (♦)';
    c_orange, 'Residential delivery';
    c_red,    'Industrial delivery ★ (P_{min}=10.5 MPa)';
};

annotation('rectangle','Position',[0.04 0.01 0.92 0.07], ...
    'Color',[0.88 0.88 0.88],'FaceColor',[0.97 0.97 0.97]);

for k = 1:size(leg_items,1)
    col  = leg_items{k,1};
    lbl  = leg_items{k,2};
    xpos = lx + (k-1)*lsep;
    annotation('ellipse','Position',[xpos, ly+0.008, 0.018, 0.030], ...
        'Color',col*0.7,'FaceColor',col,'LineWidth',1.5);
    annotation('textbox','Position',[xpos+0.022, ly, 0.14, 0.045], ...
        'String',lbl,'FontName',font,'FontSize',8,'Color',[0.2 0.2 0.2], ...
        'EdgeColor','none','VerticalAlignment','middle','FitBoxToText','off');
end

%% ── Export ───────────────────────────────────────────────────────────────
exportgraphics(fig, 'fig0_network_schematic.png', ...
    'Resolution', dpi, 'BackgroundColor', 'white');
fprintf('Saved: fig0_network_schematic.png\n');
