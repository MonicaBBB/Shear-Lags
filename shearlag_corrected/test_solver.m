% Checks of fp_solve against exact results. Run before the figure scripts.
p = fp_params();
fprintf('kconn = %.4g N/m, K = %.4g N/m, kconn/K = %.3f\n', p.kconn, p.K, p.kconn/p.K);

% 1. linear lap joint at 90 deg matches the closed form; sum(fx) = P
maxerr = 0;
for N = [3 5 8 13 19]
    o = fp_solve((pi/2)*ones(N,1), p.K, p.K, p.kconn, p.kconn, p.l0, 'disp', 1e-6*p.l0);
    f = fp_closed_form(N, p.kconn/p.K);
    maxerr = max(maxerr, max(abs(o.fx/o.P - f)));
    assert(abs(sum(o.fx)/o.P - 1) < 1e-10);
end
fprintf('1. closed form, max |error| in F/P             : %.2e\n', maxerr);

% 2. force control and displacement control agree
o1 = fp_solve((pi/2)*ones(9,1), p.K, p.K, p.kconn, p.kconn, p.l0, 'disp', p.Delta);
o2 = fp_solve((pi/2)*ones(9,1), p.K, p.K, p.kconn, p.kconn, p.l0, 'force', o1.P);
fprintf('2. disp vs force control, max |du|/Delta        : %.2e\n', max(abs(o1.u_up - o2.u_up))/p.Delta);

% 3. inclined connector: linear stiffness = ka*cos^2 + ks*sin^2
th = deg2rad(40); ka = 7*p.kconn; ks = p.kconn; N = 11;
o = fp_solve(th*ones(N,1), p.K, p.K, ka, ks, p.l0, 'disp', 1e-7*p.l0);
f = fp_closed_form(N, (ka*cos(th)^2 + ks*sin(th)^2)/p.K);
fprintf('3. inclined connector, max |error| in F/P       : %.2e\n', max(abs(o.fx/o.P - f)));

% 4. isotropic connector (rho = 1): no first-order angle dependence
r = zeros(1,5); a = [30 60 90 120 150];
for j = 1:5
    o = fp_solve(deg2rad(a(j))*ones(N,1), p.K, p.K, p.kconn, p.kconn, p.l0, 'disp', p.Delta);
    r(j) = max(o.fx)/o.P;
end
fprintf('4. rho = 1, Fmax/P at 30..150 deg               : %s\n', mat2str(r,5));

% 5. reversing the load reverses every force (frame indifference / sign)
o  = fp_solve(deg2rad(70)*ones(N,1), p.K, p.K, 5*p.kconn, p.kconn, p.l0, 'disp',  1e-6*p.l0);
on = fp_solve(deg2rad(70)*ones(N,1), p.K, p.K, 5*p.kconn, p.kconn, p.l0, 'disp', -1e-6*p.l0);
fprintf('5. load reversal, max |fx(+) + fx(-)|/max|fx|   : %.2e\n', max(abs(o.fx + on.fx))/max(abs(o.fx)));

% 6. truss connector (ks = 0) at exactly 90 deg has no linear stiffness
o = fp_solve((pi/2)*ones(N,1), p.K, p.K, p.kconn, 0, p.l0, 'disp', p.Delta);
fprintf('6. truss at 90 deg: P/(K*Delta) = %.2e, max slip/Delta = %.4f, Fmax/Fmin = %.4f\n', ...
    o.P/(p.K*p.Delta), max(o.s)/p.Delta, max(o.fx)/min(o.fx));
fprintf('   max slip / l0 = %.4f\n', max(o1.s)/p.l0);
