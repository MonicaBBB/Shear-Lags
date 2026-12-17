function p = fp_params()
%FP_PARAMS  Baseline parameters for the foot process shear lag model (SI units).
%
%   One source of truth for every figure script. All lengths are in metres,
%   stiffnesses in N/m, moduli in Pa. Values are those of the original
%   fig3.m/fig4.m scripts unless noted.
%
%   Loading (all figures): the upper major process is displaced by
%   p.Delta at its left end and the lower major process is held at its
%   right end (lap-joint loading). p.Delta = 0.02*l0, as stated in the
%   manuscript. The original scripts applied 5e-3 to 5e-2 m here.

% ---- geometry -----------------------------------------------------------
p.h    = 1e-6;      % major process height [m]
p.w    = 1e-6;      % major process width  [m]
p.Lsec = 2e-6;      % foot process spacing along the major process [m]
p.l0   = 3e-6;      % foot process rest length [m]

% ---- major process ------------------------------------------------------
p.ET   = 5e3;                       % elastic modulus [Pa]
p.K    = p.ET*p.h*p.w/p.Lsec;       % axial stiffness of one segment [N/m]

% ---- foot process unit (manuscript Eqs 2.1, 2.2, 2.8) -------------------
p.k02  = 0.7;       % upper connection stiffness [N/m]
p.k12  = 0.7;       % upper foot process core stiffness [N/m]
p.k01  = p.k02/2;   % lower connection (two act in parallel at each node)
p.k11  = p.k12/2;   % lower core
p.kGBM = 1e-3;      % GBM / adhesion stiffness [N/m] ("k_glue" in old code)

p.keff1 = 1/(1/p.k01 + 1/p.k11 + 1/p.kGBM);          % Eq 2.1
p.keff2 = 1/(1/p.k02 + 1/p.k12);                     % Eq 2.2
p.kconn = 2*p.keff1*p.keff2/(p.keff2 + 2*p.keff1);   % Eq 2.8

% ---- connector anisotropy ----------------------------------------------
% The connector resists relative displacement of its two ends with
% stiffness ks transverse to its own axis (bending/shear of the foot
% process, slit diaphragm, adhesion) and ka along its axis (stretch).
%   ks = kconn        reproduces classical shear lag at theta = 90 deg
%   ka = rho*kconn    rho = 1: isotropic connector, angle has no first-
%                     order effect; rho > 1: tilting stiffens the connector
% rho is NOT in the submitted manuscript. See README, item 2.
p.rho  = 1;

% ---- loading ------------------------------------------------------------
p.Delta = 0.02*p.l0;   % imposed end displacement [m] (2% of l0)
end
