%% Fig. 5  Effect of initial foot process angle
%
% Physics from the corrected package:
%   - imposed displacement 0.02*l0 (original: 5e-5 m = 50*l0)
%   - geometry and stiffness from fp_params (original: E = 1 GPa,
%     LT = 1 cm, l0 = 1 um, connector law read from a spreadsheet)
%   - connector elongation from the slip, Eq 2.7. The original used
%       [L(u_up) - l0 - u_up*cos(theta)] - [L(u_down) - l0 - u_down*cos(theta)]
%     which at the applied displacements reduces to (1 - cos(theta))*slip;
%     the angle dependence in the submitted Fig. 5 came from that factor.
%   - connector force resolved along the major process axis
%   - rotation from atan2 (atan fails beyond 90 deg)
%
% The angle dependence now depends on the connector anisotropy rho = ka/ks:
%   rho = 1   no first-order effect of angle (baseline)
%   rho > 1   tilting away from 90 deg stiffens the connector, shortens the
%             transfer length and raises the end force
% Stiffness ratios keff2/kGBM = 0.4 and K/kGBM = 1.4 are those of the
% submitted Fig. 5 caption (not the Table 2 baseline).
%
% Plot format follows the original fig5.m: two separate figures,
% (a) angular deflection and (b) foot process force, light-to-dark blue
% colour map, Times New Roman 28. Panel (b) is in pN because, under
% displacement control, the applied load P itself changes with angle.
clear; clc; close all;
p = fp_params();
if ~exist('figs','dir'), mkdir('figs'); end

N        = 10;
angles   = [30 45 60 75 90];           % deg
rho_list = [1 10];                     % connector anisotropy to compare
kGBM = p.kGBM;  keff2 = 0.4*kGBM;  Kmaj = 1.4*kGBM;
kc   = fp_kconn(keff2, kGBM);
xi   = ((1:N)' - 0.5)/N;
nAngles = numel(angles);

% ---- original colour map (light blue for 30 deg -> near black for 90 deg)
stops = [0   0   0.1
         0   0.3 0.8
         0.3 0.6 0.8
         0.6 0.8 1.0
         0.7 0.9 1.0];
cmap     = interp1(linspace(1,nAngles,size(stops,1)), stops, 1:nAngles);
colorMap = flipud(cmap);

% ---- original layout constants
figPos  = [100 100 900 720];
axPos   = [0.15 0.15 0.8 0.8];
axisFS  = 28;
labelFS = 28;
fontNM  = 'Times New Roman';

for ir = 1:numel(rho_list)
    rho = rho_list(ir);
    dth = zeros(N, nAngles);  Fabs = dth;
    fprintf('\nrho = ka/ks = %g\n', rho);
    for k = 1:nAngles
        th = deg2rad(angles(k));
        o  = fp_solve(th*ones(N,1), Kmaj, Kmaj, rho*kc, kc, p.l0, 'disp', p.Delta);
        Fabs(:,k) = o.F;
        dth(:,k)  = rad2deg(o.dtheta);
        klin = kc*(rho*cos(th)^2 + sin(th)^2);
        fprintf('  theta = %2d deg  k_lin/K = %.3f  P = %.3g pN  Fmax = %.3g pN  Fmax/P = %.3f  max rotation = %.3f deg\n', ...
            angles(k), klin/Kmaj, 1e12*o.P, 1e12*max(o.F), max(o.F)/o.P, max(abs(dth(:,k))));
    end

    %% (a) Angular deflection
    figure('Color','w','Position',figPos);
    ax1 = axes('Units','normalized','Position',axPos,'FontName',fontNM);
    hold(ax1,'on');
    for k = 1:nAngles
        plot(ax1, xi, dth(:,k), '-o', 'LineWidth',3, 'MarkerSize',5, ...
            'Color',colorMap(k,:), 'MarkerFaceColor',colorMap(k,:), ...
            'DisplayName', sprintf('\\theta = %d°', angles(k)));
    end
    set(ax1,'LineWidth',1.2,'FontSize',axisFS,'Box','off','FontName',fontNM);
    xlabel(ax1,'Axial Position (\xi = x/L)','Interpreter','tex','FontSize',labelFS);
    ylabel(ax1,'Angular Deflection (°)','Interpreter','tex','FontSize',labelFS);
    legend(ax1,'Location','best');
    xlim(ax1,[0 1]);  set(ax1,'XTick',0:0.2:1);
    grid(ax1,'off');
    savefig(gcf, fullfile('figs', sprintf('fig5a_angle_rho%g.fig', rho)));
    print(gcf, '-dpng', '-r300', fullfile('figs', sprintf('fig5a_angle_rho%g.png', rho)));

    %% (b) Foot process force
    figure('Color','w','Position',figPos);
    ax2 = axes('Units','normalized','Position',axPos,'FontName',fontNM);
    hold(ax2,'on');
    for k = 1:nAngles
        plot(ax2, xi, 1e12*Fabs(:,k), '-o', 'LineWidth',3, 'MarkerSize',5, ...
            'Color',colorMap(k,:), 'MarkerFaceColor',colorMap(k,:), ...
            'DisplayName', sprintf('\\theta = %d°', angles(k)));
    end
    set(ax2,'LineWidth',1.2,'FontSize',axisFS,'Box','off','FontName',fontNM);
    xlabel(ax2,'Axial Position (\xi = x/L)','Interpreter','tex','FontSize',labelFS);
    ylabel(ax2,'Foot Process Force (pN)','Interpreter','tex','FontSize',labelFS);
    legend(ax2,'Location','best');
    xlim(ax2,[0 1]);  set(ax2,'XTick',0:0.2:1);
    grid(ax2,'off');
    savefig(gcf, fullfile('figs', sprintf('fig5b_force_rho%g.fig', rho)));
    print(gcf, '-dpng', '-r300', fullfile('figs', sprintf('fig5b_force_rho%g.png', rho)));
end
