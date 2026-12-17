function [frac, mu] = fp_closed_form(N, kappa)
%FP_CLOSED_FORM  Exact linear solution for a balanced discrete lap joint.
%
%   [frac, mu] = fp_closed_form(N, kappa)
%
%   N      number of connectors
%   kappa  k_lin/K, connector stiffness over segment stiffness, where
%          k_lin = ka*cos(theta)^2 + ks*sin(theta)^2
%
%   For equal major processes and uniform connectors the slip obeys
%   K*(s(i+1) - 2 s(i) + s(i-1)) = 2*k_lin*s(i), so
%       s(i) ~ cosh(mu*(i - (N+1)/2)),   cosh(mu) = 1 + kappa
%   frac(i) is the share of the applied load P carried by connector i,
%   and frac(1) = frac(N) = Fmax/P = cosh(mu*(N-1)/2)*sinh(mu/2)/sinh(mu*N/2).
%   mu is the decay rate per segment; the continuum value is sqrt(2*kappa).
mu    = acosh(1 + kappa);
i     = (1:N)';
shape = cosh(mu*(i - (N+1)/2));
frac  = shape/sum(shape);
end
