%% Fig. 6  Application to PAN nephrosis (morphometry from Miyaki et al.)
%
% Physics from the corrected package:
%   - imposed displacement 0.02*l0 = 60 nm (original: 0.005 m, 500 times
%     the 10 um length of the major process)
%   - connector elongation from the slip, Eq 2.7, with the force resolved
%     along the major process axis
%   - the 101-step "time" loop is removed (99 of its solves were identical)
%   - Welch/ANOVA tests on AUC are removed. With forces normalised by
%     their sum, AUC = (1 - (F_1 + F_N)/2)/(N - 1) identically, and three
%     tracings of one image are technical, not biological, replicates.
%   - three distinct tracings per stage. Replicate 3 in the submitted code
%     was a copy of replicate 1; the recovered third tracing is used here.
%     The healthy replicate 3 list as recovered contained an extra 88.22
%     deg entry (20 values); it is removed so that N = 19, as in the other
%     two tracings. The angles are read from data/traced_angles.csv.
%   - uniform foot process spacing LT/N (measured spacings are not used)
%
% Outputs
%   (a) share of the applied load carried by each foot process, F/P:
%       mean across tracings (line) and range across tracings (band),
%       for rho = 1 (baseline) and rho = 10 (anisotropic connector)
%   (b) peak foot process force versus N on a major process of fixed
%       length, under fixed load and fixed displacement, relative to N = 30
% Plot format follows the original fig6.m (colours, labels, line width,
% band transparency, compact legend).
clear; clc; close all;
p = fp_params();
if ~exist('figs','dir'), mkdir('figs'); end

%% Traced angles (deg), in order along the major process
% data/traced_angles.csv: one row per foot process, columns
%   day (0 = untreated, 2, 3), tracing (1-3), position along the major
%   process (1..N), angle_deg. Three independent tracings per stage.
A = dlmread(fullfile('data','traced_angles.csv'), ',', 1, 0);
days = [0 2 3];
groups = cell(1,3);
for g = 1:3
    groups{g} = cell(1,3);
    for r = 1:3
        rows = A(:,1) == days(g) & A(:,2) == r;
        [~, order] = sort(A(rows,3));
        ang = A(rows,4);
        groups{g}{r} = ang(order).';
    end
end

%% Colours + labels (as in the original fig6.m)
col_healthy = [251 106  74]/255;  % orange
col_day2    = [ 49 163  84]/255;  % green
col_day3    = [ 33 113 181]/255;  % blue
cols  = [col_healthy; col_day2; col_day3];
names = {'Untreated (day 0)', 'PAN treated (day 2)', 'PAN treated (day 3)'};

alpha_band = 0.20;
lw         = 2.8;
figPos     = [160 100 840 520];
figPosA    = [160 100 620 600];   % Fig 6a: taller, to match the height of the inset micrographs

LT = 1e-5;                  % major process length [m], same at every stage
EA = p.ET*p.h*p.w;          % axial rigidity of the major process [N]

%% Check tracings
for g = 1:3
    n = cellfun(@numel, groups{g});
    assert(all(n == n(1)), 'Stage %d: tracings have different lengths (%s)', g, mat2str(n));
    for a = 2:3
        for b = 1:a-1
            assert(~isequal(groups{g}{a}, groups{g}{b}), 'Stage %d: tracings %d and %d are identical', g, a, b);
        end
    end
end

%% (a) Force profiles, rho = 1 (baseline) and rho = 10
for rho = [p.rho 10]
    res = struct('N',{},'F',{},'P',{},'xi',{});
    fprintf('\nrho = ka/ks = %g,  Delta = %.0f nm\n', rho, 1e9*p.Delta);
    fprintf('%-20s %3s %22s %22s %14s\n', 'stage', 'N', 'P (pN) mean [range]', 'Fmax (pN) mean [range]', 'Fmax/P mean');
    for g = 1:3
        reps = groups{g};
        N = numel(reps{1});  Kseg = EA/(LT/N);
        F = zeros(numel(reps), N);  P = zeros(numel(reps),1);
        for r = 1:numel(reps)
            o = fp_solve(deg2rad(reps{r}(:)), Kseg, Kseg, rho*p.kconn, p.kconn, p.l0, 'disp', p.Delta);
            F(r,:) = o.F';  P(r) = o.P;
        end
        res(g).N = N;  res(g).F = F;  res(g).P = P;  res(g).xi = ((1:N) - 0.5)/N;
        Fm = max(F,[],2);
        fprintf('%-20s %3d %8.2f [%5.2f %5.2f] %8.2f [%5.2f %5.2f] %14.3f\n', names{g}, N, ...
            1e12*mean(P), 1e12*min(P), 1e12*max(P), 1e12*mean(Fm), 1e12*min(Fm), 1e12*max(Fm), mean(Fm./P));
    end
    fprintf('Peak force relative to control: day 2 x%.2f, day 3 x%.2f\n', ...
        mean(max(res(2).F,[],2))/mean(max(res(1).F,[],2)), mean(max(res(3).F,[],2))/mean(max(res(1).F,[],2)));

    figure('Color','w','Position',figPosA); hold on;
    set(gca,'FontName','Times New Roman','FontSize',16);
    for g = [3 2 1]
        Fn = res(g).F./repmat(res(g).P, 1, res(g).N);
        lo = min(Fn,[],1);  hi = max(Fn,[],1);
        fill([res(g).xi fliplr(res(g).xi)], [hi fliplr(lo)], cols(g,:), 'FaceAlpha',alpha_band, 'EdgeColor','none');
    end
    for g = [3 2 1]
        Fn = res(g).F./repmat(res(g).P, 1, res(g).N);
        plot(res(g).xi, mean(Fn,1), 'Color',cols(g,:), 'LineWidth',lw);
    end
    xlabel('\xi = x/L');
    ylabel('F(\xi)/P');
    box off;  grid off;
    xlim([0 1]);
    ymax = 0;                                % leave room above the data for the legend box
    for g = 1:3, ymax = max(ymax, max(res(g).F(:)./repelem(res(g).P, res(g).N))); end
    ylim([0 ymax/0.64]);

    entries = struct([]);
    entries(1).color = col_day3;    entries(1).name = names{3};
    entries(2).color = col_day2;    entries(2).name = names{2};
    entries(3).color = col_healthy; entries(3).name = names{1};
    draw_compact_legend(gca, entries, alpha_band, lw);

    savefig(gcf, fullfile('figs', sprintf('fig6a_PAN_rho%g.fig', rho)));
    print(gcf, '-dpng', '-r300', fullfile('figs', sprintf('fig6a_PAN_rho%g.png', rho)));
end

%% (b) Peak force versus number of foot processes (uniform, theta = 90 deg)
Ns = 3:30;  R = zeros(size(Ns));  Fd = zeros(size(Ns));
for j = 1:numel(Ns)
    Kseg = EA/(LT/Ns(j));
    f = fp_closed_form(Ns(j), p.kconn/Kseg);  R(j) = f(1);          % fixed load
    o = fp_solve((pi/2)*ones(Ns(j),1), Kseg, Kseg, p.rho*p.kconn, p.kconn, p.l0, 'disp', p.Delta);
    Fd(j) = max(o.F);                                               % fixed displacement
end

figure('Color','w','Position',figPos); hold on;
set(gca,'FontName','Times New Roman','FontSize',16);
h1 = plot(Ns, R/R(end),   'k-',  'LineWidth', lw);
h2 = plot(Ns, Fd/Fd(end), 'k--', 'LineWidth', lw);
Nstage = [19 14 8];
for g = 1:3
    j = find(Ns == Nstage(g));
    plot(Nstage(g), R(j)/R(end),   'o', 'MarkerSize', 10, 'MarkerFaceColor', cols(g,:), 'MarkerEdgeColor', 'k', 'LineWidth', 1);
    plot(Nstage(g), Fd(j)/Fd(end), 's', 'MarkerSize', 10, 'MarkerFaceColor', cols(g,:), 'MarkerEdgeColor', 'k', 'LineWidth', 1);
end
xlabel('Number of foot processes, N');
ylabel(sprintf('F_{max}(N) / F_{max}(%d)', Ns(end)));
box off;  grid off;
xlim([Ns(1) Ns(end)]);
legend([h1 h2], {'Fixed load','Fixed displacement'}, 'Location','northeast', 'Box','on');
savefig(gcf, fullfile('figs','fig6b_Fmax_vs_N.fig'));
print(gcf, '-dpng', '-r300', fullfile('figs','fig6b_Fmax_vs_N.png'));

fprintf('\nFmax relative to N = 19 (uniform, theta = 90 deg):\n');
j19 = find(Ns == 19);
for n = [19 14 8 5 3]
    j = find(Ns == n);
    fprintf('  N = %2d   fixed load: x%.2f   fixed displacement: x%.2f\n', n, R(j)/R(j19), Fd(j)/Fd(j19));
end

%% ======================= LOCAL FUNCTIONS =======================
function draw_compact_legend(ax, entries, bandAlpha, lineWidth)
% Compact custom legend (from the original fig6.m):
%   NAME: [solid line icon] mean   [light band icon] range
    xl = ax.XLim; yl = ax.YLim;
    xr = xl(2) - xl(1);
    yr = yl(2) - yl(1);

    x0   = xl(1) + 0.04 * xr;
    yTop = yl(2) - 0.04 * yr;
    n    = numel(entries);
    rowH = 0.070 * yr;
    padY = 0.022 * yr;

    leftPad  = 0.020 * xr;
    rightPad = 0.020 * xr;
    gapX     = 0.012 * xr;
    iconW    = 0.045 * xr;
    bandHmul = 0.22;

    tName = gobjects(n,1);  nameW = zeros(n,1);
    for i = 1:n
        tName(i) = text(ax, xl(1), yl(1), entries(i).name, 'Visible','off', 'Units','data', ...
            'FontName',ax.FontName, 'FontSize',ax.FontSize);
        nameW(i) = tName(i).Extent(3);
    end
    tColon = text(ax, xl(1), yl(1), ':', 'Visible','off', 'Units','data', 'FontName',ax.FontName, 'FontSize',ax.FontSize);
    colonW = tColon.Extent(3);
    tMean  = text(ax, xl(1), yl(1), 'mean', 'Visible','off', 'Units','data', 'FontName',ax.FontName, 'FontSize',ax.FontSize);
    meanW  = tMean.Extent(3);
    tBand  = text(ax, xl(1), yl(1), 'range', 'Visible','off', 'Units','data', 'FontName',ax.FontName, 'FontSize',ax.FontSize);
    bandW  = tBand.Extent(3);
    delete([tName; tColon; tMean; tBand]);

    nameX  = x0 + leftPad;
    colonX = nameX + max(nameW) + gapX;
    lineX  = colonX + colonW + gapX;
    meanX  = lineX  + iconW + gapX;
    bandX  = meanX  + meanW + gapX;
    txtX   = bandX  + iconW + gapX;

    boxW = (txtX + bandW) - x0 + rightPad;
    boxH = padY + n*rowH + padY;
    y0   = yTop - boxH;

    maxBoxW = 0.92 * xr;
    if boxW > maxBoxW
        shift = boxW - maxBoxW;  boxW = maxBoxW;
        nameX = nameX - shift;  colonX = colonX - shift;  lineX = lineX - shift;
        meanX = meanX - shift;  bandX  = bandX  - shift;  txtX  = txtX  - shift;
    end

    rectangle(ax, 'Position',[x0 y0 boxW boxH], 'FaceColor',[1 1 1], 'EdgeColor',[0 0 0], 'LineWidth',0.8);
    for i = 1:n
        yc = yTop - padY - (i-0.5)*rowH;
        text(ax, nameX, yc, entries(i).name, 'VerticalAlignment','middle', 'FontName',ax.FontName, 'FontSize',ax.FontSize);
        text(ax, colonX, yc, ':', 'VerticalAlignment','middle', 'FontName',ax.FontName, 'FontSize',ax.FontSize);
        plot(ax, [lineX, lineX+iconW], [yc, yc], 'Color', entries(i).color, 'LineWidth', lineWidth);
        text(ax, meanX, yc, 'mean', 'VerticalAlignment','middle', 'FontName',ax.FontName, 'FontSize',ax.FontSize, 'Color',[0.2 0.2 0.2]);
        bandH = bandHmul * rowH;
        patch(ax, [bandX, bandX+iconW, bandX+iconW, bandX], [yc-bandH, yc-bandH, yc+bandH, yc+bandH], ...
            entries(i).color, 'FaceAlpha',bandAlpha, 'EdgeColor','none');
        text(ax, txtX, yc, 'range', 'VerticalAlignment','middle', 'FontName',ax.FontName, 'FontSize',ax.FontSize, 'Color',[0.2 0.2 0.2]);
    end
end
