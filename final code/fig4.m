function different_k_phasemap
%% -------------------------------------------------------------
% Shear-lag — Phase map + profile plot (fixed N and Lsec for all cases)
% Color (phase map): Fmax / Fapplied
% X: keff2 / k_GBM,  Y: K_primary / k_GBM   (k_GBM = k_glue)
% Preserves: k12=2*k11; k02=2*k01; k21=2*k11; k22=2*k12
% Symmetric end Dirichlet BCs -> symmetric profiles
% No plot titles; grid off; no top/right axes edges
%
% Added:
% Print R = Fmax/Fapplied at the 25 selected points:
%   K_primary/k_GBM = [0.01, 0.1, 1, 10, 100]
%   keff2/k_GBM     = [0.01, 0.1, 1, 10, 100]
%% -------------------------------------------------------------
clc; close all;

%% ===== Fixed geometry for ALL cases =====
N     = 13;
Lsec  = 2e-6;
LT    = N * Lsec; %#ok<NASGU>
h     = 1e-6;  w = 1e-6; %#ok<NASGU>
l0    = 3e-6;
theta = deg2rad(90);
stretch_target = 0.005;
k_glue = 1e-3;   % = k_GBM

%% Base spring set (scaled by alpha; relationships preserved)
base_k = 7e-1;
k11_b = base_k/2;  k01_b = base_k/2;
k12_b = 2*k11_b;   k21_b = 2*k11_b;   k22_b = 2*k12_b;   k02_b = 2*k01_b;
k_eff1_b = (1/k01_b + 1/k11_b + 1/k12_b)^-1;
k_eff2_b = (1/k02_b + 1/k21_b + 1/k22_b)^-1;

build_K = @(Kp) build_KuKd_const(N, Kp);

%% Phase-map grids (compute wider: 10^-3..10^3; view 10^-2..10^2)
x_keff2_over_kgbm = logspace(-3, 3, 81);
y_Kprim_over_kgbm = logspace(-3, 3, 81);
Rmap = nan(length(y_Kprim_over_kgbm), length(x_keff2_over_kgbm));

opts = optimoptions('fsolve','Display','off', ...
    'MaxIterations', 2000, 'MaxFunctionEvaluations', 5e4, ...
    'FunctionTolerance', 1e-12, 'StepTolerance', 1e-12);

%% ===== Phase map sweep =====
for iy = 1:length(y_Kprim_over_kgbm)
    K_primary = y_Kprim_over_kgbm(iy) * k_glue;
    [Ku, Kd]  = build_K(K_primary);

    for ix = 1:length(x_keff2_over_kgbm)
        keff2_target = x_keff2_over_kgbm(ix) * k_glue;
        alpha        = keff2_target / k_eff2_b;

        % scale primitives; preserve ALL relationships
        k11 = alpha*k11_b;   k01 = alpha*k01_b;
        k12 = 2*k11;         k21 = 2*k11;   k22 = 2*k12;   k02 = 2*k01;

        k_eff1 = (1/k01 + 1/k11 + 1/k12)^-1;

        xi_nodes      = (0:N-1)/(N-1);
        u_up_guess    = stretch_target*(1 - xi_nodes)';
        u_down_guess  = zeros(N,1);
        if N>2, u_up_guess(2) = u_up_guess(2) + 1e-12; end
        x0 = [u_up_guess; u_down_guess];

        resfun = @(x) residuals_dirichlet_symmetric(l0, theta, x, N, Ku, Kd, ...
                    stretch_target, k_glue, k_eff1, keff2_target);
        try
            x_sol = fsolve(resfun, x0, opts);
        catch
            Rmap(iy,ix) = NaN;
            continue
        end

        u_up   = x_sol(1:N);
        u_down = x_sol(N+1:end);

        Delta = sqrt((cos(theta)*l0+(u_up-u_down)).^2 + (sin(theta)*l0)^2) - l0;
        Ff    = foot_force(Delta, k_glue, k_eff1, keff2_target);

        F_applied = sum(abs(Ff));
        F_max     = max(abs(Ff));
        if isfinite(F_applied) && F_applied > 0
            Rmap(iy,ix) = F_max / F_applied;
        else
            Rmap(iy,ix) = NaN;
        end
    end
end

%% ===== Print R = Fmax/Fapplied at selected 5x5 points =====
x_report = [1e-2, 1e-1, 1, 10, 100];
y_report = [1e-2, 1e-1, 1, 10, 100];

fprintf('\n============================================================\n');
fprintf('R = Fmax/Fapplied at selected grid points\n');
fprintf('Rows:    K_primary/k_GBM = [0.01, 0.1, 1, 10, 100]\n');
fprintf('Columns: keff2/k_GBM     = [0.01, 0.1, 1, 10, 100]\n');
fprintf('============================================================\n\n');

R_selected = nan(length(y_report), length(x_report));

for iy = 1:length(y_report)
    [iy_idx, y_act] = nearest_idx(y_Kprim_over_kgbm, y_report(iy));
    fprintf('K_primary/k_GBM target = %-7g (actual grid = %-9.4g):\n', y_report(iy), y_act);

    for ix = 1:length(x_report)
        [ix_idx, x_act] = nearest_idx(x_keff2_over_kgbm, x_report(ix));
        R_selected(iy, ix) = Rmap(iy_idx, ix_idx);

        fprintf('  keff2/k_GBM target = %-7g (actual grid = %-9.4g)  -->  R = %.6f\n', ...
            x_report(ix), x_act, R_selected(iy, ix));
    end
    fprintf('\n');
end

fprintf('Matrix form (rows = K_primary/k_GBM, cols = keff2/k_GBM):\n');
disp(R_selected);

T_selected = array2table(R_selected, ...
    'VariableNames', {'x_0p01','x_0p1','x_1','x_10','x_100'}, ...
    'RowNames',      {'y_0p01','y_0p1','y_1','y_10','y_100'});
disp(T_selected);

fprintf('============================================================\n\n');

%% ---- Phase map figure (fixed big size; axes/cbar positions) ----
figPos = [100 100 1100 820];
axPos  = [0.18 0.16 0.64 0.74];   % shared axes size
cbPos  = [0.84 0.16 0.02 0.74];   % slim colorbar

figure('Color','w','Position',figPos);
imagesc(x_keff2_over_kgbm, y_Kprim_over_kgbm, Rmap);

ax = gca;
set(ax,'YDir','normal','FontName','Times New Roman','FontSize',28, ...
       'Box','off','XScale','log','YScale','log', ...
       'Units','normalized','Position',axPos);
xlim([1e-2 1e2]); ylim([1e-2 1e2]);
xlabel('k_{eff2} / k_{GBM}','FontSize',28,'Interpreter','tex');
ylabel('K_{primary} / k_{GBM}','FontSize',28,'Interpreter','tex');
grid off;

c = colorbar('Location','eastoutside');
set(c,'Units','normalized','Position',cbPos);
c.Label.String      = 'F_{max} / F_{applied}';
c.Label.FontSize    = 24;
c.Label.Interpreter = 'tex';

xticks(10.^(-2:2)); yticks(10.^(-2:2));
xticklabels({'10^{-2}','10^{-1}','10^{0}','10^{1}','10^{2}'});
yticklabels({'10^{-2}','10^{-1}','10^{0}','10^{1}','10^{2}'});

finiteMask = isfinite(Rmap);
if nnz(finiteMask) >= 0.6 * numel(Rmap)
    hold on;
    Zc = fill_nans_nearest(Rmap);
    try
        contour(x_keff2_over_kgbm, y_Kprim_over_kgbm, Zc, 0.2:0.2:0.8, ...
                'LineColor',[0 0 0], 'ShowText','on');
    catch
    end
end

%% ===== Profile plot (EXACT SAME figure & axes size as phasemap) =====
Kprim_ratio_for_profiles = 1;
K_primary_profile        = Kprim_ratio_for_profiles * k_glue;
[Ku_p, Kd_p]             = build_K(K_primary_profile);

xi_nodes = (0:N-1)/(N-1);

keff2_ratios = [0.2 0.5 1 2 5];
nAngles2 = numel(keff2_ratios);

S0 = 0.20; S1 = 1.00;
V0 = 1.00; V1 = 0.20;
gamma = 1.5;
t  = linspace(0,1,nAngles2)';
tg = t.^gamma;
S  = (1-tg)*S0 + tg*S1;
V  = (1-tg)*V0 + tg*V1;
H  = zeros(nAngles2,1);
colorMap2 = hsv2rgb([H S V]);

figure('Color','w','Position',figPos);
ax2 = axes('Units','normalized','Position',axPos); hold(ax2,'on');

for r = 1:nAngles2
    keff2_target = keff2_ratios(r) * k_glue;
    alpha        = keff2_target / k_eff2_b;

    k11 = alpha*k11_b;  k01 = alpha*k01_b;
    k12 = 2*k11;        k21 = 2*k11;   k22 = 2*k12;   k02 = 2*k01;
    k_eff1 = (1/k01 + 1/k11 + 1/k12)^-1;

    u_up_guess    = stretch_target*(1 - xi_nodes)';
    u_down_guess  = zeros(N,1);
    if N>2, u_up_guess(2) = u_up_guess(2) + 1e-12; end
    x0 = [u_up_guess; u_down_guess];

    x_sol = fsolve(@(x) residuals_dirichlet_symmetric(l0, theta, x, N, Ku_p, Kd_p, ...
                    stretch_target, k_glue, k_eff1, keff2_target), x0, opts);

    u_up   = x_sol(1:N);
    u_down = x_sol(N+1:end);

    Delta_nodes = sqrt((cos(theta)*l0+(u_up-u_down)).^2 + (sin(theta)*l0)^2) - l0;
    Ff_nodes    = foot_force(Delta_nodes, k_glue, k_eff1, keff2_target);

    F_applied = sum(abs(Ff_nodes));
    if ~(isfinite(F_applied) && F_applied > 0), continue; end
    y_prof = abs(Ff_nodes) / F_applied;

    plot(ax2, xi_nodes, y_prof, '-o', ...
        'LineWidth', 3, 'MarkerSize', 5, ...
        'Color', colorMap2(r,:), ...
        'MarkerFaceColor', colorMap2(r,:), ...
        'DisplayName', sprintf('%.2g', keff2_ratios(r)));
end

set(ax2,'FontName','Times New Roman','FontSize',28,'Box','off', ...
        'XLim',[0 1]);
xlabel(ax2,'Axial Position (\xi = x/L)','FontSize',28,'Interpreter','tex');
ylabel(ax2,'F(\xi)/F_{applied}','FontSize',28,'Interpreter','tex');

lg = legend(ax2,'Location','best','Box','on','Interpreter','tex');
t = title(lg,'k_{eff2}/k_{GBM}','Interpreter','tex');
set(lg,'FontWeight','normal');
set(t, 'FontWeight','normal','FontName','Times New Roman');
grid(ax2,'off');

end % ===== end main =====


%% ===================== Local functions =====================

function [Ku, Kd] = build_KuKd_const(N, Kp)
    K_base = Kp*ones(N,1);
    Ku = zeros(N); Kd = zeros(N);
    for i = 1:N
        if i==1
            Ku(i,i)=K_base(i); Ku(i,i+1)=-K_base(i);
            Kd(i,i)=K_base(i); Kd(i,i+1)=-K_base(i);
        elseif i==N
            Ku(i,i-1)=-K_base(i-1); Ku(i,i)=K_base(i-1);
            Kd(i,i-1)=-K_base(i-1); Kd(i,i)=K_base(i-1);
        else
            Ku(i,i-1)=-K_base(i-1); Ku(i,i)=K_base(i-1)+K_base(i); Ku(i,i+1)=-K_base(i);
            Kd(i,i-1)=-K_base(i-1); Kd(i,i)=K_base(i-1)+K_base(i); Kd(i,i+1)=-K_base(i);
        end
    end
end

function R = residuals_dirichlet_symmetric(l0, th, x, N, Ku, Kd, stretch, k, k1, k2)
    u_up   = x(1:N);
    u_down = x(N+1:end);

    delta  = sqrt((cos(th)*l0+(u_up-u_down)).^2 + (sin(th)*l0)^2) - l0;
    Ff     = foot_force(delta, k, k1, k2);

    Ru = Ku*u_up + Ff;
    Rd = Kd*u_down - Ff;

    Ru(1)   = u_up(1)   -  0.5*stretch;
    Rd(1)   = u_down(1) +  0.5*stretch;
    Ru(end) = u_up(end) +  0.5*stretch;
    Rd(end) = u_down(end)-  0.5*stretch;

    R = [Ru; Rd];
end

function Ff = foot_force(delta, k, k1, k2)
    k_eq = 1/(1/k1 + 1/k);
    d1   = delta .* k2 ./ (k2 + 2*k_eq);
    d2   = delta - d1;
    Ff   = d2 .* k2;
end

function Zfilled = fill_nans_nearest(Z)
    mask = ~isnan(Z);
    if all(~mask, 'all')
        Zfilled = Z;
        return;
    end
    [I,J] = ndgrid(1:size(Z,1), 1:size(Z,2));
    Ii = I(mask);  Jj = J(mask);  Vv = Z(mask);
    Zfilled = Z;
    F = scatteredInterpolant(double(Ii(:)), double(Jj(:)), double(Vv(:)), ...
                             'nearest', 'nearest');
    Zfilled(~mask) = F(I(~mask), J(~mask));
end

function [idx, actual_val] = nearest_idx(vec, target)
    [~, idx] = min(abs(log10(vec) - log10(target)));
    actual_val = vec(idx);
end