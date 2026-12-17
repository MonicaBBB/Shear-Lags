function out = fp_solve(theta, Kup, Kdn, ka, ks, l0, loadtype, loadval)
%FP_SOLVE  Two major processes coupled by N inclined foot process connectors.
%
%   out = fp_solve(theta, Kup, Kdn, ka, ks, l0, loadtype, loadval)
%
%   theta    N x 1  initial connector angle to the major process axis [rad]
%   Kup,Kdn  scalar or (N-1) x 1 segment stiffness of the upper and lower
%            major process [N/m]
%   ka, ks   scalar or N x 1 connector stiffness along and transverse to
%            the connector axis [N/m]
%   l0       connector rest length [m]
%   loadtype 'disp'  : u_up(1) = loadval [m]
%            'force' : axial force loadval [N] applied at upper node 1
%            In both cases u_down(N) = 0 (lap-joint loading).
%
%   Kinematics. s = u_up - u_down is the relative axial displacement
%   (slip) of the two ends of a connector. The deformed length is
%       L = sqrt((l0*cos(theta) + s)^2 + (l0*sin(theta))^2)   (Eq 2.7)
%   The axial part of the connector carries tension T = ka*(L - l0) along
%   its current direction. The transverse part carries V = ks*sin(theta)*s.
%   The force each connector transfers between the major processes,
%   resolved along the major process axis, is
%       fx = T*(l0*cos(theta) + s)/L + ks*sin(theta)^2*s
%   which linearises to (ka*cos^2 + ks*sin^2)*s. fx opposes slip of either
%   sign; the original scripts applied the unsigned, unprojected connector
%   force, which is wrong for negative slip and for theta ~= 0.
%
%   Output fields
%     u_up, u_down  nodal displacements [m]
%     s             slip [m]
%     fx            axial force transferred by each connector [N]
%     F             magnitude of the connector force, sqrt(T^2 + V^2) [N]
%     P             applied axial load [N]; sum(fx) = P by equilibrium
%     dtheta        rotation of each connector [rad]
%     iter, relres  Newton iterations used and final relative residual

theta = theta(:);  N = numel(theta);
if isscalar(Kup), Kup = Kup*ones(N-1,1); end
if isscalar(Kdn), Kdn = Kdn*ones(N-1,1); end
if isscalar(ka),  ka  = ka*ones(N,1);    end
if isscalar(ks),  ks  = ks*ones(N,1);    end
ka = ka(:); ks = ks(:);

Au = assemble(Kup(:), N);
Ad = assemble(Kdn(:), N);
c  = cos(theta);  sn = sin(theta);  b = l0*sn;

Fext = zeros(N,1);
if strcmp(loadtype,'force'), Fext(1) = loadval; end

x = zeros(2*N,1);
kscale = max([Kup(:); Kdn(:)]);
if strcmp(loadtype,'disp'), fscale = kscale*abs(loadval); else, fscale = abs(loadval); end
if fscale == 0, fscale = 1; end

relres = Inf;
for iter = 1:60
    u = x(1:N);  v = x(N+1:end);  s = u - v;
    a  = l0*c + s;
    L  = sqrt(a.^2 + b.^2);
    T  = ka.*(L - l0);
    fx = T.*a./L + ks.*sn.^2.*s;
    dfx = ka.*( (a./L).^2 + (L - l0).*b.^2./L.^3 ) + ks.*sn.^2;

    Ru = Au*u + fx - Fext;
    Rd = Ad*v - fx;
    D  = diag(dfx);
    J  = [Au + D, -D; -D, Ad + D];

    % boundary conditions
    if strcmp(loadtype,'disp')
        Ru(1) = kscale*(u(1) - loadval);
        J(1,:) = 0;  J(1,1) = kscale;
    end
    Rd(N) = kscale*v(N);
    J(2*N,:) = 0;  J(2*N,2*N) = kscale;

    R = [Ru; Rd];
    relres = norm(R)/fscale;
    if relres < 1e-12 && iter > 1, break; end
    x = x - J\R;
end
if relres > 1e-8
    warning('fp_solve:noConvergence','Newton did not converge (relres = %.2e).', relres);
end

u = x(1:N);  v = x(N+1:end);  s = u - v;
a  = l0*c + s;   L = sqrt(a.^2 + b.^2);
T  = ka.*(L - l0);
V  = ks.*sn.*s;
fx = T.*a./L + ks.*sn.^2.*s;

out.u_up   = u;
out.u_down = v;
out.s      = s;
out.fx     = fx;
out.F      = sqrt(T.^2 + V.^2);
out.P      = Au(1,:)*u + fx(1);
out.dtheta = theta - atan2(b, a);
out.iter   = iter;
out.relres = relres;
end

function A = assemble(K, N)
% Axial stiffness matrix of a chain of N nodes joined by N-1 segments.
A = zeros(N);
for i = 1:N-1
    A(i,i)     = A(i,i)     + K(i);
    A(i+1,i+1) = A(i+1,i+1) + K(i);
    A(i,i+1)   = A(i,i+1)   - K(i);
    A(i+1,i)   = A(i+1,i)   - K(i);
end
end
