%% -------------------------------------------------------------
% Two-adherend shear-lag model
% BCs: u_up(1)=stretch(t), u_down(N)=0 (bottom-right fixed)
% Fixed segment length: changing N => longer total length (LT = N*Lsec)
% Adds optional normalization for comparing SHAPE.
%% -------------------------------------------------------------
clear; clc; close all;

normalize_curves = true;   % << set to false to plot raw forces [N]

%% 1. Geometry and material data
N_values = [3, 5, 7,10, 15]; % number of segments per layer
Lsec = 2e-6;         % [m] FIXED segment length (user request)
ET   = 5e3;          % Pa
h    = 1e-6;         % m
w    = 1e-6;         % m
t_l  = 10;           % s (loading ramp length)
l0   = 3e-6;         % relaxed spring length (vertical connector)
theta = deg2rad(90);

%% 2. Foot-process stiffnesses
base_k = 7e-1;
k11 = base_k/2; k01 = base_k/2;
k12 = 2*k11;   k02 = 2*k01;
k_eff1 = 1/(1/k01 + 1/k11);
k_eff2 = 1/(1/k02 + 1/k12);
k_glue = 1e-3;
k_eq = ((2 / (1/k_eff1 + 1/k_glue))^-1 + k_eff2^-1)^-1; % used to build G (analytical)

%% 3. Storage
max_Ff_all    = cell(length(N_values), 1);
x_num_n_all   = cell(length(N_values), 1);
Force_est_all = cell(length(N_values), 1);
x_est_n_all   = cell(length(N_values), 1);

%% 4. Loop over N values (LT grows with N; L per segment fixed)
for n_idx = 1:length(N_values)
    N  = N_values(n_idx);
    L  = Lsec;                 % << fixed segment length
    LT = N * Lsec;             % << total length grows with N
    Ln = L*ones(N,1);          % segment lengths vector

    %% Axial stiffness matrices for each adherend
    K_base = ET*h*w./Ln;       % same per-segment since Ln is constant
    Ku = zeros(N); Kd = zeros(N);
    for i = 1:N
        if i == 1
            Ku(i,i)   = K_base(i);      Ku(i,i+1) = -K_base(i);
            Kd(i,i)   = K_base(i);      Kd(i,i+1) = -K_base(i);
        elseif i == N
            Ku(i,i-1) = -K_base(i-1);   Ku(i,i)   = K_base(i-1);
            Kd(i,i-1) = -K_base(i-1);   Kd(i,i)   = K_base(i-1);
        else
            Ku(i,i-1) = -K_base(i-1);   Ku(i,i) = K_base(i-1) + K_base(i); Ku(i,i+1) = -K_base(i);
            Kd(i,i-1) = -K_base(i-1);   Kd(i,i) = K_base(i-1) + K_base(i); Kd(i,i+1) = -K_base(i);
        end
    end

    %% Row replacement for u_up(1)=stretch(t)
    Kc = Ku;
    Kc(1,:) = 0; Kc(1,1) = 1;

    %% Nonlinear solve over loading ramp
    u_up_all   = zeros(N, t_l);
    u_down_all = zeros(N, t_l);
    Ff_all     = zeros(N, t_l);

    opts = optimoptions('fsolve', 'Display', 'off', ...
        'TolFun', 1e-10, 'MaxIter', 1000);

    for jj = 1:t_l
        stretch_t = 0.005 * jj;      % total relative stretch between layers
        x = (0:N-1)/(N-1);
        u_up_guess   = stretch_t * (1 - x)';  % linear ramp on top
        u_down_guess = zeros(N,1);            % bottom initially flat
        x0 = [u_up_guess; u_down_guess];

        x_sol = fsolve(@(x) residuals(l0, theta, x, N, Ku, Kd, Kc, stretch_t, ...
                                      k_glue, k_eff1, k_eff2), x0, opts);

        u_up   = x_sol(1:N);
        u_down = x_sol(N+1:end);

        u_up_all(:,jj)   = u_up;
        u_down_all(:,jj) = u_down;

        % exact connector elongation and network force (per spring group)
        Delta = sqrt((cos(theta)*l0+(u_up-u_down)).^2 + (sin(theta)*l0)^2) - l0;
        Ff_all(:,jj) = foot_force(Delta, k_glue, k_eff1, k_eff2); % [N]
    end

    % Numerical profile: take max |Ff| across time for each connector
    max_Ff_all{n_idx}  = max(abs(Ff_all), [], 2);           % [N] per group
    x_num_n_all{n_idx} = (0:N-1)/(N-1);                     % normalized x along the (longer) LT

    %% Analytical shear-lag (balanced-joint cosh profile; nonzero at midspan)
    E1 = ET; E2 = ET; t1 = h; t2 = h; H = l0; Lb = LT; A = h*w;

    % ---- Effective shear modulus G mapping for FIXED segment length ----
    % With fixed Lsec, connector density is 1/Lsec (constant w.r.t. N),
    % so G should NOT scale with N. Use G ∝ k_eq * Lsec / (w*H).
    G = (k_eq * Lsec) / (w * H)*1.5;

    omega = sqrt((G/H)*((E1*t1 + E2*t2)/(E1*t1*E2*t2)));

    x_est = linspace(-Lb/2, Lb/2, 400);
    x_est_n_all{n_idx} = (x_est + Lb/2)/Lb;

    % ---- Scale choice for analytical (general Volkersen form) ----
    % Numerical per-connector force profile (max over time at each x_i)
    num_force_profile = max_Ff_all{n_idx};          % [N]
    P = max(num_force_profile) / w; % [Pa] mean numerical shear
    
    % Shape function phi(x) so that tau(x) = P * phi(x)
    beta = (E2*t2 - E1*t1) / (E1*t1 + E2*t2);
    phi  = (omega ./ (2*sinh(omega*Lb/2))) .* cosh(omega*x_est) ...
         + (omega ./ (2*cosh(omega*Lb/2))) .* beta .* sinh(omega*x_est);
    
    
    
    % Analytical shear stress and force per connector
    tau_est = P .* phi;                              % [Pa]
    Force_est_all{n_idx} = tau_est * A;              % [N]
end

%% Plot (normalized or raw)
figure('Color','w','Position',[100 100 1200 800]); % large window

N_plot = [3, 5, 7, 15];                   % the cases you want to show
panel_labels = {'(a)','(b)','(c)','(d)'}; % panel letters

for sp_idx = 1:length(N_plot)
    % Find the index for this N in N_values
    n_idx = find(N_values == N_plot(sp_idx));
    
    ax = subplot(2,2,sp_idx); % 2x2 grid of subplots
    
    % Normalize for shape comparison
    num_raw  = max_Ff_all{n_idx};
    ana_raw  = Force_est_all{n_idx};
    num_norm = num_raw / max(num_raw);
    ana_norm = ana_raw / max(ana_raw);

    % Plot
    p1 = plot(x_num_n_all{n_idx}, num_norm, '-o', 'LineWidth', 2, ...
        'DisplayName', 'Discrete'); hold on;
    p2 = plot(x_est_n_all{n_idx}, ana_norm, '--', 'LineWidth', 2, ...
        'DisplayName', 'Continuous');

    % Legend INSIDE only in (a), let MATLAB place it non-overlapping
    if sp_idx == 1
        lg = legend([p1 p2],'Location','best','FontSize',14,'Box','on');
        set(lg,'AutoUpdate','off','FontName','Times New Roman');
    else
        legend('off');
    end

    % Axes cosmetics
    set(ax,'FontSize',18,'FontName','Times New Roman','Box','on');  
    xlim([0 1]); ylim([0 1]);

    % ===== Panel label (a)-(d) OUTSIDE (top-left) =====
    pos = ax.Position; % [left bottom width height], normalized
    annotation('textbox', [pos(1)-0.065, pos(2)+pos(4)+0.015, 0.06, 0.04], ...
        'String', panel_labels{sp_idx}, 'FontSize',18,'FontWeight','bold', ...
        'FontName','Times New Roman', ...
        'LineStyle','none','HorizontalAlignment','left','VerticalAlignment','top');

    % ===== "N = xxx" block INSIDE (top-right) =====
    text(0.9, 0.97, sprintf('N = %d', N_plot(sp_idx)), ...
        'Units','normalized','FontSize',14,'FontName','Times New Roman', ...
        'HorizontalAlignment','right','VerticalAlignment','top', ...
        'BackgroundColor','w','EdgeColor','k','LineWidth',0.75, ...
        'Margin',2,'Clipping','on');
end

% -------- Common X and Y labels --------
han = axes(gcf,'visible','off'); 
han.XLabel.Visible='on';
han.YLabel.Visible='on';
xlabel(han,'Axial Position (\xi = x/L)','FontSize',20,'FontName','Times New Roman');
ylabel(han,'F(\xi)/F_{max}','FontSize',20,'FontName','Times New Roman');

% Extra spacing for labels
han.XLabel.Units = 'normalized';
han.YLabel.Units = 'normalized';
han.XLabel.Position = [0.5, -0.09, 0];
han.YLabel.Position = [-0.085, 0.5, 0];

%% ---------------- Local functions ----------------
function R = residuals(l0, th, x, N, Ku, Kd, Kc, stretch, k, k1, k2)
    u_up   = x(1:N);
    u_down = x(N+1:end);
    delta  = sqrt((cos(th)*l0+(u_up-u_down)).^2 + (sin(th)*l0)^2) - l0;
    Ff     = foot_force(delta, k, k1, k2);

    Ru = Kc*u_up + Ff;     % top equilibrium + Dirichlet at node 1 via Kc
    Rd = Kd*u_down - Ff;   % bottom equilibrium

    % Constraints:
    % enforce total relative stretch between layers
    Ru(1)   = sum(u_up) - sum(u_down) - stretch;
    % fix bottom-right node to remove rigid body mode
    Rd(end) = u_down(end);

    R = [Ru; Rd];
end

function Ff = foot_force(delta, k, k1, k2)
    % Network: upper composite k1eff in series with glue k, then interacting with lower k2
    k_eq = 1 / (1/k1 + 1/k);         % series of (upper composite) with glue
    d1   = delta .* k2 ./ (k2 + 2*k_eq);
    d2   = delta - d1;
    Ff   = d2 .* k2;                 % force in the vertical spring group
end
