function kconn = fp_kconn(keff2, kGBM)
%FP_KCONN  Combined connector stiffness from keff2 and kGBM.
%
%   With the symmetry conditions k01 = k02/2 and k11 = k12/2, manuscript
%   Eqs 2.1, 2.2 and 2.8 reduce to
%
%       1/kconn = 2/keff2 + 1/(2*kGBM)
%
%   so the five springs enter the network only through kconn. Inputs may
%   be arrays of the same size.
kconn = 1 ./ (2./keff2 + 1./(2*kGBM));
end
