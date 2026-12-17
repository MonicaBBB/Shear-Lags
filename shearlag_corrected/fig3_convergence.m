%% Fig. 3  Discrete foot process network versus continuum shear lag
%
% Physics from the corrected package (fp_params, fp_solve, fp_closed_form):
%   - imposed displacement 0.02*l0 (original fig3.m used 0.005 to 0.05 m)
%   - lap-joint loading, identical to Figs 4 to 6
%   - continuum parameter omega = sqrt(2*kconn/(K*Lsec^2)), Eq 2.11
%     (original: G = kconn*Lsec/(w*H)*1.5, omega 18% low)
%   - discrete nodes at the centres of their tributary lengths,
%     xi_i = (i - 1/2)/N, so both models share the overlap length N*Lsec
%   - forces plotted as fractions of the applied load P (not rescaled to
%     each curve's own maximum), so amplitude errors are visible
% Plot format follows the original fig3.m (2x2 panels, outside panel
% letters, boxed N label, '-o' discrete / '--' continuum, Times New Roman).
clear; clc; close all;
p = fp_params();
if ~exist('figs','dir'), mkdir('figs'); end

N_plot = [3 5 7 15];
theta0 = pi/2;                       % perpendicular foot processes
kappa  = p.kconn/p.K;                % connector / segment stiffness
omegaL = sqrt(2*kappa);              % omega*Lsec, continuum (Eq 2.11)
[~, mu] = fp_closed_form(3, kappa);  % exact discrete decay rate per segment

fprintf('kconn/K = %.3f   omega*Lsec = %.3f   discrete mu = %.3f\n', kappa, omegaL, mu);
fprintf('transfer length = %.2f segments = %.2f um\n', 1/omegaL, 1e6*p.Lsec/omegaL);
fprintf('keff2/kGBM = %.3g   K/kGBM = %.3g\n\n', p.keff2/p.kGBM, p.K/p.kGBM);

figure('Color','w','Position',[100 100 1200 800]);
panel_labels = {'(a)','(b)','(c)','(d)'};
for sp_idx = 1:numel(N_plot)
    N  = N_plot(sp_idx);
    o  = fp_solve(theta0*ones(N,1), p.K, p.K, p.rho*p.kconn, p.kconn, p.l0, 'disp', p.Delta);
    Fd = o.fx/o.P;                              % discrete, share of P
    xi = ((1:N)' - 0.5)/N;                      % node positions

    % continuum: share of P carried by a tributary length Lsec centred at x
    LT  = N*p.Lsec;   om = omegaL/p.Lsec;
    x   = linspace(-LT/2, LT/2, 400);
    Fc  = (om*p.Lsec/2)*cosh(om*x)/sinh(om*LT/2);
    Fci = (om*p.Lsec/2)*cosh(om*(xi - 0.5)*LT)/sinh(om*LT/2);

    ax = subplot(2,2,sp_idx);
    p1 = plot(xi, Fd, '-o', 'LineWidth', 2, 'DisplayName', 'Discrete'); hold on;
    p2 = plot((x + LT/2)/LT, Fc, '--', 'LineWidth', 2, 'DisplayName', 'Continuous');

    if sp_idx == 1
        lg = legend([p1 p2],'Location','best','FontSize',14,'Box','on');
        set(lg,'AutoUpdate','off','FontName','Times New Roman');
    else
        legend('off');
    end

    set(ax,'FontSize',18,'FontName','Times New Roman','Box','on');
    xlim([0 1]); ylim([0 0.7]);

    pos = ax.Position;
    annotation('textbox', [pos(1)-0.065, pos(2)+pos(4)+0.015, 0.06, 0.04], ...
        'String', panel_labels{sp_idx}, 'FontSize',18,'FontWeight','bold', ...
        'FontName','Times New Roman', ...
        'LineStyle','none','HorizontalAlignment','left','VerticalAlignment','top');

    text(0.9, 0.97, sprintf('N = %d', N), ...
        'Units','normalized','FontSize',14,'FontName','Times New Roman', ...
        'HorizontalAlignment','right','VerticalAlignment','top', ...
        'BackgroundColor','w','EdgeColor','k','LineWidth',0.75, ...
        'Margin',2,'Clipping','on');

    fprintf('N = %2d  Fmax/P discrete = %.4f  continuum = %.4f  (%.1f%% error)   max slip/l0 = %.4f\n', ...
        N, max(Fd), max(Fci), 100*(max(Fci)/max(Fd) - 1), max(abs(o.s))/p.l0);
end

han = axes(gcf,'visible','off');
han.XLabel.Visible = 'on';
han.YLabel.Visible = 'on';
xlabel(han,'Axial Position (\xi = x/L)','FontSize',20,'FontName','Times New Roman');
ylabel(han,'F(\xi)/P','FontSize',20,'FontName','Times New Roman');
han.XLabel.Units = 'normalized';
han.YLabel.Units = 'normalized';
han.XLabel.Position = [0.5, -0.09, 0];
han.YLabel.Position = [-0.085, 0.5, 0];

savefig(gcf, fullfile('figs','fig3_convergence.fig'));
print(gcf, '-dpng', '-r300', fullfile('figs','fig3_convergence.png'));

%% Supplementary: continuum error versus connector spacing
% The continuum solution is accurate when the connector spacing is small
% compared with the transfer length (omega*Lsec << 1); N is not the
% controlling quantity.
N = 15;  wl = logspace(-1, log10(2), 25);  err = zeros(size(wl));
for j = 1:numel(wl)
    f  = fp_closed_form(N, wl(j)^2/2);
    fc = (wl(j)/2)*cosh(wl(j)*(N-1)/2)/sinh(wl(j)*N/2);
    err(j) = 100*abs(fc/f(1) - 1);
end
figure('Color','w','Position',[150 150 900 720]);
ax = axes('Units','normalized','Position',[0.15 0.15 0.8 0.8]);
loglog(ax, wl, err, '-o', 'LineWidth', 3, 'MarkerSize', 5); hold on;
loglog(ax, omegaL*[1 1], [min(err) max(err)], 'k--', 'LineWidth', 1.5);
set(ax,'FontName','Times New Roman','FontSize',24,'Box','off','LineWidth',1.2);
xlabel(ax,'\omega L_{sec}','Interpreter','tex');
ylabel(ax,'Error in end force (%)','Interpreter','tex');
legend(ax,{'N = 15','Baseline'}, 'Location','northwest');
savefig(gcf, fullfile('figs','fig3_supp_continuum_error.fig'));
print(gcf, '-dpng', '-r300', fullfile('figs','fig3_supp_continuum_error.png'));
