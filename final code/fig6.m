%% =======================================================================
%  Shear-lag statistics (STANDARD): AUC-based comparisons
%  Tests:
%    (1) Pairwise Welch t-tests on AUC with Holm correction (3 contrasts)
%    (2) One-way ANOVA on AUC + Tukey–Kramer post-hoc
%  Figures (ALL legends are compact custom legends):
%    - AUC distributions (normal approximation)
%    - Force curves with 95% CI ribbons
%    - Difference-from-untreated curves with 95% CI
%
%  Compact legend format per entry:
%    NAME: [solid line icon] mean   [light band icon] 95% CI
% ========================================================================

clear; clc;

%% ---------------- THETA REPLICATES (deg -> rad) ----------------
% ---------- Replicate 1 ----------
theta_h_1 = deg2rad([97.54 72.90 95.77 79.77 94.46 75.02 83.90 83.23 96.95 86.51 112.38 77.07 90.56 81.19 94.05 91.43 78.56 100.64 87.94]');
theta_day2_1 = deg2rad([103.80 84.24 101.01 110.20 93.92 117.27 108.10 154.02 127.76 161.33 127.25 154.00 117.50 144.35]');
theta_day3_1 = deg2rad([123.98 112.49 99.27 122.98 121.85 102.16 108.58 136.41]');

% ---------- Replicate 2 ----------
theta_h_2 = deg2rad([101.97 65.93 108.15 78.75 88.31 75.39 88.82 71.31 92.97 85.02 112.59 86.05 104.89 91.21 89.35 87.48 80.97 110.60 78.48]');
theta_day2_2 = deg2rad([107.42 88.82 88.22 109.42 94.75 111.95 109.75 148.42 132.97 155.56 122.90 140.42 117.11 120.57]');
theta_day3_2 = deg2rad([129.91 107.83 111.07 116.16 123.89 112.47 103.44 137.70]');

% ---------- Replicate 3 ----------
theta_h_3 = deg2rad([97.54 72.90 95.77 79.77 94.46 75.02 83.90 83.23 96.95 86.51 112.38 77.07 90.56 81.19 94.05 91.43 78.56 100.64 87.94]');
theta_day2_3 = deg2rad([103.80 84.24 101.01 110.20 93.92 117.27 108.10 154.02 127.76 161.33 127.25 154.00 117.50 144.35]');
theta_day3_3 = deg2rad([123.98 112.49 99.27 122.98 121.85 102.16 108.58 136.41]');

theta_groups_day3 = {theta_day3_1, theta_day3_2, theta_day3_3};
theta_groups_day2 = {theta_day2_1, theta_day2_2, theta_day2_3};
theta_groups_h    = {theta_h_1,    theta_h_2,    theta_h_3};

%% ---------------- Shared parameters ----------------
ET  = 5e3; h = 1e-6; w = 1e-6; LT = 1e-5; l0 = 3e-6;
t_vec = 0:5:500; t_l = 10;
base_k = 7e-1;

k11=base_k/2; k12=base_k/2; k01=base_k/2;
k21=2*k11;    k22=2*k12;    k02=2*k01;

k_eff1 = 1/(1/k01+1/k11+1/k12);
k_eff2 = 1/(1/k02+1/k21+1/k22);

k_glue = 1e-3;

opts = optimoptions('fsolve','Display','off','TolFun',1e-10,'MaxIter',1000);

compute_Ff = @(theta) local_force_curve(theta, ET, h, w, LT, l0, t_vec, t_l, ...
                                        k_glue, k_eff1, k_eff2, opts);

%% ==================== Build aligned matrices per group ===================
[x_ref, F_day3, F_day2, F_h] = build_align_all(theta_groups_day3, theta_groups_day2, theta_groups_h, compute_Ff);

%% ===================== Scalar endpoint: AUC =========================
auc  = @(F) trapz(x_ref, F, 2);
AUC_d2 = auc(F_day2);
AUC_d3 = auc(F_day3);
AUC_h  = auc(F_h);

%% ===================== TEST (1): Welch + Holm on AUC ====================
pairs = {AUC_d2, AUC_h;  AUC_d3, AUC_h;  AUC_d2, AUC_d3};
pair_names = {'day2 - healthy','day3 - healthy','day2 - day3'};
p_raw = zeros(1,3);
g_hedges = zeros(1,3);
dm_ci = zeros(3,2);

for i=1:3
    x = pairs{i,1}; y = pairs{i,2};
    [~,p_raw(i)] = ttest2(x, y, 'Vartype','unequal');
    g_hedges(i)  = hedges_g(x, y);
    dm_ci(i,:)   = welch_ci(x, y, 0.05);
end

[p_sort, idx] = sort(p_raw);
adj = [min(3*p_sort(1),1), min(2*p_sort(2),1), min(1*p_sort(3),1)];
p_holm = zeros(1,3); p_holm(idx) = adj;

fprintf('\n== (1) Welch t-tests on AUC with Holm correction ==\n');
for i=1:3
    fprintf('%-16s : p_raw=%.4g, p_Holm=%.4g, Hedges g=%.3f, Δmean CI95%%=[%.4f, %.4f]\n', ...
        pair_names{i}, p_raw(i), p_holm(i), g_hedges(i), dm_ci(i,1), dm_ci(i,2));
end

%% =========== TEST (2): One-way ANOVA on AUC + Tukey–Kramer =============
AUC_all = [AUC_d2; AUC_d3; AUC_h];
grp_all = [repmat({'day2'},numel(AUC_d2),1);
           repmat({'day3'},numel(AUC_d3),1);
           repmat({'healthy'},numel(AUC_h),1)];

[p_anova, ~, stats] = anova1(AUC_all, grp_all, 'off');
fprintf('\n== (2) One-way ANOVA on AUC ==\nANOVA p = %.4g\n', p_anova);

[c, ~, ~, gnames] = multcompare(stats, 'CType','tukey-kramer', 'Display','off');
fprintf('\n-- Tukey–Kramer pairwise on AUC (adj p-values) --\n');
print_tukey('day2','healthy', c, gnames);
print_tukey('day3','healthy', c, gnames);
print_tukey('day2','day3',   c, gnames);

fprintf('\nDone with scalar AUC tests.\n');

%% =================== Colors + labels (consistent) ===================
col_day2    = [ 49 163  84]/255;  % green
col_day3    = [ 33 113 181]/255;  % blue
col_healthy = [251 106  74]/255;  % orange

lab_day3    = 'PAN treated (day 3)';
lab_day2    = 'PAN treated (day 2)';
lab_healthy = 'Untreated (day 0)';

% %% =================== FIGURE 1: AUC distributions ===================
% allAUC = [AUC_d2; AUC_d3; AUC_h];
% 
% margin = 0.01;
% x_min = min(allAUC) - margin;
% x_max = max(allAUC) + margin;
% x_grid = linspace(x_min, x_max, 400);
% 
% mu2_A = mean(AUC_d2); sd2_A = std(AUC_d2);
% mu3_A = mean(AUC_d3); sd3_A = std(AUC_d3);
% muh_A = mean(AUC_h);  sdh_A = std(AUC_h);
% 
% pdf2 = normpdf(x_grid, mu2_A, sd2_A);
% pdf3 = normpdf(x_grid, mu3_A, sd3_A);
% pdfh = normpdf(x_grid, muh_A, sdh_A);
% 
% figure('Color','w','Position',[150 120 840 520]); hold on;
% set(gca,'FontName','Times New Roman','FontSize',15);
% 
% alpha_auc = 0.30;
% 
% fill([x_grid fliplr(x_grid)], [pdf3 zeros(size(pdf3))], col_day3,    'FaceAlpha',alpha_auc, 'EdgeColor','none');
% fill([x_grid fliplr(x_grid)], [pdf2 zeros(size(pdf2))], col_day2,    'FaceAlpha',alpha_auc, 'EdgeColor','none');
% fill([x_grid fliplr(x_grid)], [pdfh zeros(size(pdfh))], col_healthy, 'FaceAlpha',alpha_auc, 'EdgeColor','none');
% 
% plot(x_grid, pdf3, 'Color',col_day3,    'LineWidth',2.2);
% plot(x_grid, pdf2, 'Color',col_day2,    'LineWidth',2.2);
% plot(x_grid, pdfh, 'Color',col_healthy, 'LineWidth',2.2);
% 
% xlabel('Normalized AUC of F(\xi)/F_{applied}');
% ylabel('Density');
% title('AUC distributions by group (normal approximation)');
% box off;
% grid off;                     % <<< requested
% xlim([x_min x_max]);
% 
% entries = struct([]);
% entries(1).color = col_day3;    entries(1).name = lab_day3;
% entries(2).color = col_day2;    entries(2).name = lab_day2;
% entries(3).color = col_healthy; entries(3).name = lab_healthy;
% 
% draw_compact_legend(gca, entries, alpha_auc, 2.2);

%% ===== FIGURE 2: Force curves with 95% CI ribbons =======================
groupStats = @(F) deal(mean(F,1), std(F,[],1)./sqrt(size(F,1)), size(F,1));

[mu2, se2, n2] = groupStats(F_day2);
[mu3, se3, n3] = groupStats(F_day3);
[muh, seh, nH] = groupStats(F_h);

t2 = tinv(0.975, n2-1);
t3 = tinv(0.975, n3-1);
tH = tinv(0.975, nH-1);

lo2 = mu2 - t2.*se2; hi2 = mu2 + t2.*se2;
lo3 = mu3 - t3.*se3; hi3 = mu3 + t3.*se3;
loH = muh - tH.*seh; hiH = muh + tH.*seh;

figure('Color','w','Position',[160 100 840 520]); hold on;
set(gca,'FontName','Times New Roman','FontSize',16);

alpha_ci = 0.20;
lw = 2.8;

fill([x_ref fliplr(x_ref)], [hi3 fliplr(lo3)], col_day3,    'FaceAlpha',alpha_ci, 'EdgeColor','none');
fill([x_ref fliplr(x_ref)], [hi2 fliplr(lo2)], col_day2,    'FaceAlpha',alpha_ci, 'EdgeColor','none');
fill([x_ref fliplr(x_ref)], [hiH fliplr(loH)], col_healthy, 'FaceAlpha',alpha_ci, 'EdgeColor','none');

plot(x_ref, mu3, 'Color',col_day3,    'LineWidth',lw);
plot(x_ref, mu2, 'Color',col_day2,    'LineWidth',lw);
plot(x_ref, muh, 'Color',col_healthy, 'LineWidth',lw);

xlabel('\xi = x/L');
ylabel('F(\xi)/F_{applied}');
title('');                    % <<< requested: delete title for Figure 2
box off;
grid off;                     % <<< requested
xlim([min(x_ref) max(x_ref)]);

entries = struct([]);
entries(1).color = col_day3;    entries(1).name = lab_day3;
entries(2).color = col_day2;    entries(2).name = lab_day2;
entries(3).color = col_healthy; entries(3).name = lab_healthy;

draw_compact_legend(gca, entries, alpha_ci, lw);

% %% === FIGURE 3: Difference-from-untreated with 95% CI ====================
% diff2 = mu2 - muh;
% diff3 = mu3 - muh;
% 
% se_diff2 = sqrt(se2.^2 + seh.^2);
% se_diff3 = sqrt(se3.^2 + seh.^2);
% 
% df_2H = n2 + nH - 2;
% df_3H = n3 + nH - 2;
% 
% t_2H = tinv(0.975, df_2H);
% t_3H = tinv(0.975, df_3H);
% 
% lo_diff2 = diff2 - t_2H.*se_diff2;
% hi_diff2 = diff2 + t_2H.*se_diff2;
% lo_diff3 = diff3 - t_3H.*se_diff3;
% hi_diff3 = diff3 + t_3H.*se_diff3;
% 
% figure('Color','w','Position',[180 110 860 520]); hold on;
% set(gca,'FontName','Times New Roman','FontSize',16);
% 
% yline(0, 'k--', 'LineWidth',1.4);
% 
% alpha_diff = 0.22;
% lw_diff = 2.6;
% 
% fill([x_ref fliplr(x_ref)], [hi_diff3 fliplr(lo_diff3)], col_day3, 'FaceAlpha',alpha_diff, 'EdgeColor','none');
% fill([x_ref fliplr(x_ref)], [hi_diff2 fliplr(lo_diff2)], col_day2, 'FaceAlpha',alpha_diff, 'EdgeColor','none');
% 
% plot(x_ref, diff3, 'Color',col_day3, 'LineWidth',lw_diff);
% plot(x_ref, diff2, 'Color',col_day2, 'LineWidth',lw_diff);
% 
% xlabel('\xi = x/L');
% ylabel('\DeltaF(\xi)/F_{applied} (vs Untreated)');
% title('Difference-from-untreated force curves with 95% CI');
% box off;
% grid off;                     % <<< requested
% xlim([min(x_ref) max(x_ref)]);
% 
% entries = struct([]);
% entries(1).color = col_day3; entries(1).name = 'Day 3 - Untreated';
% entries(2).color = col_day2; entries(2).name = 'Day 2 - Untreated';
% 
% draw_compact_legend(gca, entries, alpha_diff, lw_diff);

%% ======================= LOCAL FUNCTIONS =======================

function draw_compact_legend(ax, entries, bandAlpha, lineWidth)
% Compact custom legend (NO overlap):
%   NAME: [solid line icon] mean   [light band icon] 95% CI
% Uses dynamic text extents to place columns safely.

    xl = ax.XLim; yl = ax.YLim;
    xr = xl(2) - xl(1);
    yr = yl(2) - yl(1);

    % Box location (top-left)
    x0   = xl(1) + 0.04 * xr;
    yTop = yl(2) - 0.04 * yr;

    n = numel(entries);

    rowH = 0.070 * yr;
    padY = 0.022 * yr;

    % ---- spacing (data units) ----
    leftPad  = 0.020 * xr;
    rightPad = 0.020 * xr;
    gapX     = 0.012 * xr;

    iconW    = 0.045 * xr;
    bandHmul = 0.22;

    % ---- measure text widths in DATA units ----
    tName = gobjects(n,1);
    nameW = zeros(n,1);
    for i = 1:n
        tName(i) = text(ax, xl(1), yl(1), entries(i).name, ...
            'Visible','off', 'Units','data', ...
            'FontName',ax.FontName, 'FontSize',ax.FontSize);
        ext = tName(i).Extent;
        nameW(i) = ext(3);
    end

    tColon = text(ax, xl(1), yl(1), ':', ...
        'Visible','off', 'Units','data', ...
        'FontName',ax.FontName, 'FontSize',ax.FontSize);
    colonW = tColon.Extent(3);

    tMean = text(ax, xl(1), yl(1), 'mean', ...
        'Visible','off', 'Units','data', ...
        'FontName',ax.FontName, 'FontSize',ax.FontSize);
    meanW = tMean.Extent(3);

    tCI = text(ax, xl(1), yl(1), '95% CI', ...
        'Visible','off', 'Units','data', ...
        'FontName',ax.FontName, 'FontSize',ax.FontSize);
    ciW = tCI.Extent(3);

    delete([tName; tColon; tMean; tCI]);

    maxNameW = max(nameW);

    % ---- dynamic columns ----
    nameX  = x0 + leftPad;
    colonX = nameX + maxNameW + gapX;
    lineX  = colonX + colonW + gapX;
    meanX  = lineX  + iconW + gapX;
    bandX  = meanX  + meanW + gapX;
    ciX    = bandX  + iconW + gapX;

    % ---- box size ----
    contentW = (ciX + ciW) - x0;
    boxW = contentW + rightPad;
    boxH = padY + n*rowH + padY;
    y0 = yTop - boxH;

    % clamp if too wide (shift left)
    maxBoxW = 0.92 * xr;
    if boxW > maxBoxW
        shift = boxW - maxBoxW;
        boxW = maxBoxW;
        nameX  = nameX  - shift;
        colonX = colonX - shift;
        lineX  = lineX  - shift;
        meanX  = meanX  - shift;
        bandX  = bandX  - shift;
        ciX    = ciX    - shift;
    end

    rectangle(ax, 'Position',[x0 y0 boxW boxH], ...
        'FaceColor',[1 1 1], 'EdgeColor',[0 0 0], 'LineWidth',0.8);

    for i = 1:n
        yc = yTop - padY - (i-0.5)*rowH;

        text(ax, nameX, yc, entries(i).name, ...
            'VerticalAlignment','middle', 'FontName',ax.FontName, 'FontSize',ax.FontSize);
        text(ax, colonX, yc, ':', ...
            'VerticalAlignment','middle', 'FontName',ax.FontName, 'FontSize',ax.FontSize);

        plot(ax, [lineX, lineX+iconW], [yc, yc], ...
            'Color', entries(i).color, 'LineWidth', lineWidth);

        text(ax, meanX, yc, 'mean', ...
            'VerticalAlignment','middle', 'FontName',ax.FontName, 'FontSize',ax.FontSize, ...
            'Color',[0.2 0.2 0.2]);

        bandH = bandHmul * rowH;
        patch(ax, ...
            [bandX, bandX+iconW, bandX+iconW, bandX], ...
            [yc-bandH, yc-bandH, yc+bandH, yc+bandH], ...
            entries(i).color, 'FaceAlpha',bandAlpha, 'EdgeColor','none');

        text(ax, ciX, yc, '95% CI', ...
            'VerticalAlignment','middle', 'FontName',ax.FontName, 'FontSize',ax.FontSize, ...
            'Color',[0.2 0.2 0.2]);
    end
end

function [x_ref, F_day3, F_day2, F_h] = build_align_all(theta_groups_day3, theta_groups_day2, theta_groups_h, compute_Ff)
    all_theta = [theta_groups_day3, theta_groups_day2, theta_groups_h];
    nrep_d3 = numel(theta_groups_day3);
    nrep_d2 = numel(theta_groups_day2);
    nrep_h  = numel(theta_groups_h);

    F_list = cell(numel(all_theta),1); X_list = cell(numel(all_theta),1);
    for i = 1:numel(all_theta)
        [F_list{i}, X_list{i}] = compute_Ff(all_theta{i});
    end

    [~, idx_ref] = max(cellfun(@numel, X_list));
    x_ref = X_list{idx_ref}(:).';
    interp1safe = @(x,y,xi) interp1(x(:), y(:), xi, 'pchip', 'extrap');

    F_day3 = zeros(nrep_d3, numel(x_ref));
    for k = 1:nrep_d3
        F_day3(k,:) = interp1safe(X_list{k}, F_list{k}, x_ref);
    end

    F_day2 = zeros(nrep_d2, numel(x_ref));
    for k = 1:nrep_d2
        idx = nrep_d3 + k;
        F_day2(k,:) = interp1safe(X_list{idx}, F_list{idx}, x_ref);
    end

    F_h = zeros(nrep_h, numel(x_ref));
    for k = 1:nrep_h
        idx = nrep_d3 + nrep_d2 + k;
        F_h(k,:) = interp1safe(X_list{idx}, F_list{idx}, x_ref);
    end
end

function g = hedges_g(x, y)
    nx = numel(x); ny = numel(y);
    sx2 = var(x,1); sy2 = var(y,1);
    sp2 = ((nx-1)*sx2 + (ny-1)*sy2) / (nx+ny-2);
    g0  = (mean(x) - mean(y)) / sqrt(sp2 + eps);
    J   = 1 - 3/(4*(nx+ny)-9);
    g   = g0 * J;
end

function ci = welch_ci(x, y, alpha)
    vx = var(x); vy = var(y);
    nx = numel(x); ny = numel(y);
    se = sqrt(vx/nx + vy/ny);
    df = (vx/nx + vy/ny)^2 / ((vx^2)/(nx^2*(nx-1)) + (vy^2)/(ny^2*(ny-1)));
    tcrit = tinv(1 - alpha/2, max(df,1));
    dm = mean(x) - mean(y);
    ci = [dm - tcrit*se, dm + tcrit*se];
end

function print_tukey(g1, g2, c, gnames)
    i1 = find(strcmp(gnames,g1)); i2 = find(strcmp(gnames,g2));
    row = [];
    for r=1:size(c,1)
        if c(r,1)==i1 && c(r,2)==i2, row = c(r,:); break; end
        if c(r,1)==i2 && c(r,2)==i1, row = [c(r,2), c(r,1), -c(r,5), -c(r,4), -c(r,3), c(r,6)]; break; end
    end
    if isempty(row)
        fprintf('%s - %s : (not found)\n', g1, g2); return;
    end
    fprintf('%-16s : diff=%.4f, CI=[%.4f, %.4f], adj p=%.4g\n', ...
        [g1 ' - ' g2], row(4), row(3), row(5), row(6));
end

function [Fnorm_nodes, xnum] = local_force_curve(theta, ET, h, w, LT, l0, t_vec, t_l, k_glue, k_eff1, k_eff2, opts)
    N = numel(theta);
    L = LT / N; Ln = L*ones(N,1);

    K_base = ET*h*w./Ln;
    Ku = zeros(N); Kd = zeros(N);
    for i = 1:N
        if i == 1
            Ku(i,i)   = K_base(i);      Ku(i,i+1) = -K_base(i);
            Kd(i,i)   = K_base(i);      Kd(i,i+1) = -K_base(i);
        elseif i == N
            Ku(i,i-1) = -K_base(i-1);   Ku(i,i)   = K_base(i-1);
            Kd(i,i-1) = -K_base(i-1);   Kd(i,i)   = K_base(i-1);
        else
            Ku(i,i-1) = -K_base(i-1);   Ku(i,i)=K_base(i-1)+K_base(i); Ku(i,i+1)=-K_base(i);
            Kd(i,i-1) = -K_base(i-1);   Kd(i,i)=K_base(i-1)+K_base(i); Kd(i,i+1)=-K_base(i);
        end
    end
    Kc = Ku; Kc(1,:) = 0; Kc(1,1)=1;

    Ff = zeros(N,length(t_vec));
    for jj = 1:length(t_vec)
        t = t_vec(jj);
        stretch_t = 0.005 * min(t/t_l,1);
        x = (0:N-1)/(N-1);
        x0 = [stretch_t * (1 - x)'; zeros(N,1)];
        x_sol = fsolve(@(x) residuals(l0,theta,x,N,Ku,Kd,Kc,stretch_t,k_glue,k_eff1,k_eff2), x0, opts);
        u_up = x_sol(1:N); u_down = x_sol(N+1:end);

        Delta = sqrt(u_up.^2.*sin(theta).^2 + (l0+u_up.*cos(theta)).^2) ...
              - (l0+u_up.*cos(theta)) ...
              - (sqrt(u_down.^2.*sin(theta).^2 + (l0+u_down.*cos(theta)).^2) ...
              - (l0+u_down.*cos(theta)));

        Ff(:,jj) = foot_force(Delta,k_glue,k_eff1,k_eff2);
    end

    F_nodes   = max(abs(Ff),[],2);
    F_applied = sum(abs(F_nodes));
    if F_applied<=0 || ~isfinite(F_applied), F_applied=1; end

    Fnorm_nodes = F_nodes / F_applied;
    xnum  = (0:N-1)/(N-1);
end

function R = residuals(l0,theta,x,N,Ku,Kd,Kc,stretch,k,k1,k2)
    u_up   = x(1:N);
    u_down = x(N+1:end);
    delta = sqrt(u_up.^2.*sin(theta).^2 + (l0+u_up.*cos(theta)).^2) ...
          - (l0+u_up.*cos(theta)) ...
          - (sqrt(u_down.^2.*sin(theta).^2 + (l0+u_down.*cos(theta)).^2) ...
          - (l0+u_down.*cos(theta)));
    Ff = foot_force(delta,k,k1,k2);
    Ru   = Ku*u_up   + Ff;
    Rd   = Kd*u_down - Ff;
    Ru(1)   = Kc(1,:)*u_up - stretch;
    Rd(end) = u_down(end);
    R = [Ru; Rd];
end

function Ff = foot_force(delta,k,k1,k2)
    k_eq = 1 / (1/k1 + (1/k));
    d1   = delta .* k2 ./ (k2 + 2*k_eq);
    d2   = delta - d1;
    Ff   = d2 .* k2;
end
