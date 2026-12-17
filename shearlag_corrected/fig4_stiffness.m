%% Fig. 4  Effect of stiffness on the foot process force distribution
%
% Axes (the original axis labels were right; the submitted caption was not):
%   x:  keff2/kGBM   foot process unit stiffness over GBM stiffness
%   y:  K/kGBM       major process segment stiffness over GBM stiffness
% Colour: Fmax/P, the share of the applied load carried by the most
% heavily loaded foot process. 1/N = uniform sharing, 1/2 = all load at
% the two ends.
%
% Physics from the corrected package:
%   - imposed displacement 0.02*l0 (original: 0.005 m)
%   - lap-joint loading, as in Figs 3, 5, 6 (original prescribed opposite
%     end slips with an unsigned connector force, so the right half was
%     loaded with the wrong sign)
%   - normalisation by the applied load P (= sum of transferred forces)
%   - supplementary figure: the map is a function of kconn/K alone
% Plot format follows the original fig4.m (figure/axes size, fonts, red
% HSV ramp for panel a, imagesc + labelled contours for panel b).
% The original panel b passed logspace vectors to imagesc on log axes;
% imagesc spaces pixels linearly, so the image was mis-registered. Here the
% image is drawn in log10 coordinates with 10^k tick labels.
clear; clc; close all;
p = fp_params();
if ~exist('figs','dir'), mkdir('figs'); end

N      = 13;
theta0 = (pi/2)*ones(N,1);
kGBM   = p.kGBM;
xi     = ((1:N)' - 0.5)/N;

figPos = [100 100 1100 820];
axPos  = [0.18 0.16 0.64 0.74];
cbPos  = [0.84 0.16 0.02 0.74];

%% (a) Force profiles for a range of keff2/kGBM at K/kGBM = 1
ratios = [0.2 0.5 1 2 5];
Kmaj   = 1*kGBM;

nR = numel(ratios);                     % original colour ramp (red, light -> dark)
S0 = 0.20; S1 = 1.00; V0 = 1.00; V1 = 0.20; gam = 1.5;
tg = linspace(0,1,nR)'.^gam;
colorMap2 = hsv2rgb([zeros(nR,1), (1-tg)*S0 + tg*S1, (1-tg)*V0 + tg*V1]);

figure('Color','w','Position',figPos);
ax2 = axes('Units','normalized','Position',axPos); hold(ax2,'on');
for r = 1:nR
    kc = fp_kconn(ratios(r)*kGBM, kGBM);
    o  = fp_solve(theta0, Kmaj, Kmaj, p.rho*kc, kc, p.l0, 'disp', p.Delta);
    plot(ax2, xi, o.fx/o.P, '-o', 'LineWidth', 3, 'MarkerSize', 5, ...
        'Color', colorMap2(r,:), 'MarkerFaceColor', colorMap2(r,:), ...
        'DisplayName', sprintf('%.2g', ratios(r)));
    fprintf('keff2/kGBM = %-4g  kconn/kGBM = %.3f  kconn/K = %.3f  Fmax/P = %.4f\n', ...
        ratios(r), kc/kGBM, kc/Kmaj, max(o.fx)/o.P);
end
set(ax2,'FontName','Times New Roman','FontSize',28,'Box','off','XLim',[0 1]);
xlabel(ax2,'Axial Position (\xi = x/L)','FontSize',28,'Interpreter','tex');
ylabel(ax2,'F(\xi)/P','FontSize',28,'Interpreter','tex');
lg = legend(ax2,'Location','best','Box','on','Interpreter','tex');
tt = title(lg,'k_{eff2}/k_{GBM}','Interpreter','tex');
set(lg,'FontWeight','normal');
set(tt,'FontWeight','normal','FontName','Times New Roman');
grid(ax2,'off');
savefig(gcf, fullfile('figs','fig4a_profiles.fig'));
print(gcf, '-dpng', '-r300', fullfile('figs','fig4a_profiles.png'));

%% (b) Phase map of Fmax/P
xr = logspace(-2, 2, 81);        % keff2/kGBM
yr = logspace(-2, 2, 81);        % K/kGBM
Rmap = zeros(numel(yr), numel(xr));
for iy = 1:numel(yr)
    for ix = 1:numel(xr)
        kc = fp_kconn(xr(ix)*kGBM, kGBM);
        o  = fp_solve(theta0, yr(iy)*kGBM, yr(iy)*kGBM, p.rho*kc, kc, p.l0, 'disp', p.Delta);
        Rmap(iy,ix) = max(o.fx)/o.P;
    end
end

figure('Color','w','Position',figPos);
imagesc(log10(xr), log10(yr), Rmap);
ax = gca;
set(ax,'YDir','normal','FontName','Times New Roman','FontSize',28, ...
       'Box','off','Units','normalized','Position',axPos);
xlim([-2 2]); ylim([-2 2]);
xlabel('k_{eff2} / k_{GBM}','FontSize',28,'Interpreter','tex');
ylabel('K / k_{GBM}','FontSize',28,'Interpreter','tex');
grid off;

c = colorbar('Location','eastoutside');
set(c,'Units','normalized','Position',cbPos);
c.Label.String      = 'F_{max} / P';
c.Label.FontSize    = 24;
c.Label.Interpreter = 'tex';

xticks(-2:2); yticks(-2:2);
xticklabels({'10^{-2}','10^{-1}','10^{0}','10^{1}','10^{2}'});
yticklabels({'10^{-2}','10^{-1}','10^{0}','10^{1}','10^{2}'});

hold on;
contour(log10(xr), log10(yr), Rmap, 0.2:0.2:0.8, 'LineColor',[0 0 0], 'ShowText','on');
savefig(gcf, fullfile('figs','fig4b_phasemap.fig'));
print(gcf, '-dpng', '-r300', fullfile('figs','fig4b_phasemap.png'));

%% Values at the 5 x 5 grid quoted in Section 3(b)
rep = [1e-2 1e-1 1 10 100];
fprintf('\nFmax/P  (rows: K/kGBM = %s; columns: keff2/kGBM = %s)\n', mat2str(rep), mat2str(rep));
Rsel = zeros(5);
for iy = 1:5
    for ix = 1:5
        kc = fp_kconn(rep(ix)*kGBM, kGBM);
        f  = fp_closed_form(N, kc/(rep(iy)*kGBM));
        Rsel(iy,ix) = f(1);
    end
end
disp(Rsel);
dK = Rsel(2:end,:)./Rsel(1:end-1,:) - 1;     % tenfold increase in K
dk = Rsel(:,2:end)./Rsel(:,1:end-1) - 1;     % tenfold increase in keff2
fprintf('Tenfold increase in K/kGBM     : Fmax/P changes by %+.0f%% to %+.0f%% (mean %+.0f%%)\n', ...
    100*min(dK(:)), 100*max(dK(:)), 100*mean(dK(:)));
fprintf('Tenfold increase in keff2/kGBM : Fmax/P changes by %+.0f%% to %+.0f%% (mean %+.0f%%)\n', ...
    100*min(dk(:)), 100*max(dk(:)), 100*mean(dk(:)));

%% Supplementary Fig. S1: collapse of every map point onto kconn/K
[XR, YR] = meshgrid(xr, yr);
kap  = fp_kconn(XR*kGBM, kGBM)./(YR*kGBM);
kk   = logspace(log10(min(kap(:))), log10(max(kap(:))), 200);
Rth  = zeros(size(kk));
for j = 1:numel(kk), f = fp_closed_form(N, kk(j)); Rth(j) = f(1); end
Rcf = zeros(size(kap));
for j = 1:numel(kap), f = fp_closed_form(N, kap(j)); Rcf(j) = f(1); end
fprintf('\nCollapse: max |map - closed form| = %.2e\n', max(abs(Rmap(:) - Rcf(:))));

figure('Color','w','Position',figPos);
ax3 = axes('Units','normalized','Position',axPos); hold(ax3,'on');
plot(ax3, kap(:), Rmap(:), 'o', 'MarkerSize', 4, 'Color', [0.6 0.6 0.6]);
plot(ax3, kk, Rth, 'k-', 'LineWidth', 3);
plot(ax3, kk, (1/N)*ones(size(kk)), 'k:', 'LineWidth', 2);
set(ax3,'XScale','log','FontName','Times New Roman','FontSize',28,'Box','off');
xlabel(ax3,'k_{conn} / K','Interpreter','tex');
ylabel(ax3,'F_{max} / P','Interpreter','tex');
legend(ax3,{'Phase map points','Closed form','Uniform sharing, 1/N'}, 'Location','northwest','Box','on');
grid(ax3,'off');
savefig(gcf, fullfile('figs','fig4_supp_collapse.fig'));
print(gcf, '-dpng', '-r300', fullfile('figs','fig4_supp_collapse.png'));
