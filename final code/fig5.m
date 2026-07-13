% Two-adherend shear-lag model — prescribed stretch; normalized force & angle change

clear; 
clc; 
close all;

%% 1) Geometry / material
N  = 10;
ET = 1e9;          % Pa
h  = 1e-6;         % m
w  = 1e-6;         % m
LT = 0.01;         % m
L  = LT / N;

Ln = L * ones(N,1);
l0 = 1e-6;         % relaxed connector length

theta_values = deg2rad([30 45 60 75 90]); % radians
theta_deg    = round(rad2deg(theta_values));

%% 2) Loading: prescribed total stretch at upper-left node
max_stretch = 5e-5;   % m
stretch_t   = max_stretch;

%% 3) Experimental connector F-Δ map
excel_path = "C:\Users\monic\OneDrive\Documents\research\shear lags\unit\force_disp_maxF.xlsx";

T = readtable(excel_path);
disp_exp  = T.Displacement_m;
force_exp = T.MaxForce_N;

%% 4) Axial stiffness matrices
K  = ET*h*w ./ Ln;

Ku = zeros(N);
Kd = zeros(N);

for i = 1:N

    if i == 1
        
        Ku(i,i)   = K(i);
        Ku(i,i+1) = -K(i);
        
        Kd(i,i)   = K(i);
        Kd(i,i+1) = -K(i);

    elseif i == N
        
        Ku(i,i-1) = -K(i-1);
        Ku(i,i)   =  K(i-1);
        
        Kd(i,i-1) = -K(i-1);
        Kd(i,i)   =  K(i-1) + K(i);

    else
        
        Ku(i,i-1) = -K(i-1);
        Ku(i,i)   =  K(i-1) + K(i);
        Ku(i,i+1) = -K(i);
        
        Kd(i,i-1) = -K(i-1);
        Kd(i,i)   =  K(i-1) + K(i);
        Kd(i,i+1) = -K(i);

    end

end

%% 5) Solve for each angle
xi = linspace(0,1,N).';

F_over_Fapplied = zeros(N,length(theta_values));
Fapplied_equiv  = zeros(1,length(theta_values));
angle_change_deg = zeros(N,length(theta_values));

for k = 1:length(theta_values)

    theta = theta_values(k);

    % Initial guess
    xlin = (0:N-1)/(N-1);
    up0  = stretch_t * (1 - xlin.^2)';
    
    dn0  = zeros(N,1);
    dn0(end) = 0;

    x0 = [up0; dn0];

    opts = optimoptions('fsolve', ...
        'Display','off', ...
        'TolFun',1e-10, ...
        'TolX',1e-10, ...
        'MaxIter',1e4);

    xsol = fsolve(@(x) residuals_stretchBC(l0,theta,x,N,Ku,Kd,stretch_t,disp_exp,force_exp), x0, opts);

    up = xsol(1:N);
    dn = xsol(N+1:end);

    %% Connector force profile

    delta = sqrt(up.^2 * sin(theta)^2 + (l0 + up*cos(theta)).^2) ...
          - (l0 + up*cos(theta)) ...
          - (sqrt(dn.^2 * sin(theta)^2 + (l0 + dn*cos(theta)).^2) ...
          - (l0 + dn*cos(theta)));

    Ff = interp1(disp_exp, force_exp, delta, "linear", "extrap");

    % Equivalent applied force
    Fapplied_equiv(k) = Ku(1,:)*up + Ff(1);

    % Normalize
    F_over_Fapplied(:,k) = Ff / Fapplied_equiv(k);

    %% Angle change profile

    s = up - dn;

    theta_final = atan( (l0*sin(theta)) ./ (l0*cos(theta) + s) );

    angle_change_deg(:,k) = rad2deg(theta - theta_final);

end

%% Custom colormap

nAngles = length(theta_values);

stops = [ ...
0   0   0.1
0   0.3 0.8
0.3 0.6 0.8
0.6 0.8 1.0
0.7 0.9 1.0 ];

cmap = interp1(linspace(1,nAngles,size(stops,1)),stops,1:nAngles);

colorMap = flipud(cmap);

%% Layout constants

figPos  = [100 100 900 720];
axPos   = [0.15 0.15 0.8 0.8];

axisFS  = 28;
labelFS = 28;

fontNM = 'Times New Roman';

%% Plot #1: Force distribution

figure('Color','w','Position',figPos)

ax1 = axes('Units','normalized','Position',axPos,'FontName',fontNM);
hold(ax1,'on')

for k = 1:nAngles

    plot(ax1, xi, F_over_Fapplied(:,k), '-o', ...
        'LineWidth',3, ...
        'MarkerSize',5, ...
        'Color',colorMap(k,:), ...
        'MarkerFaceColor',colorMap(k,:), ...
        'DisplayName', sprintf('\\theta = %d°', theta_deg(k)));

end

set(ax1,'LineWidth',1.2,'FontSize',axisFS,'Box','off','FontName',fontNM)

xlabel(ax1,'Axial Position (\xi = x/L)','Interpreter','tex','FontSize',labelFS)
ylabel(ax1,'F(\xi)/F_{applied}','Interpreter','tex','FontSize',labelFS)

legend(ax1,'Location','best')

xlim(ax1,[0 1])
set(ax1,'XTick',0:0.2:1)

grid(ax1,'off')

%% Plot #2: Angular deflection

figure('Color','w','Position',figPos)

ax2 = axes('Units','normalized','Position',axPos,'FontName',fontNM);
hold(ax2,'on')

for k = 1:nAngles

    plot(ax2, xi, angle_change_deg(:,k), '-o', ...
        'LineWidth',3, ...
        'MarkerSize',5, ...
        'Color',colorMap(k,:), ...
        'MarkerFaceColor',colorMap(k,:), ...
        'DisplayName', sprintf('\\theta = %d°', theta_deg(k)));

end

set(ax2,'LineWidth',1.2,'FontSize',axisFS,'Box','off','FontName',fontNM)

xlabel(ax2,'Axial Position (\xi = x/L)','Interpreter','tex','FontSize',labelFS)
ylabel(ax2,'Angular Deflection (°)','Interpreter','tex','FontSize',labelFS)

legend(ax2,'Location','best')

xlim(ax2,[0 1])
set(ax2,'XTick',0:0.2:1)

grid(ax2,'off')

%% Residual function

function R = residuals_stretchBC(l,theta,x,N,Ku,Kd,stretch_t,disp_exp,force_exp)

up = x(1:N);
dn = x(N+1:end);

delta = sqrt(up.^2 * sin(theta)^2 + (l + up*cos(theta)).^2) ...
      - (l + up*cos(theta)) ...
      - (sqrt(dn.^2 * sin(theta)^2 + (l + dn*cos(theta)).^2) ...
      - (l + dn*cos(theta)));

Ff = interp1(disp_exp, force_exp, delta, "linear", "extrap");

Ru = Ku*up + Ff;
Rd = Kd*dn - Ff;

% Boundary conditions
Ru(1) = up(1) - stretch_t;
Rd(N) = dn(N);

R = [Ru; Rd];

end