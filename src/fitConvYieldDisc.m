function [curve, z, zS] = fitConvYieldDisc(fut, S, Rfut, par)
% FITCONVYIELDDISC Referensmetod, steg 2: diskretiserad convenience yield ur futures (rapport 4.6).
%
% Blomvalls (2017) diskretiserade metod med samma villkor och straff som
% splinen (fitConvYield), men en terminsränta f_s per dag (dt = 1/365):
%   min  sum_t g(t*dt) * ((f_{t+1} - 2f_t + f_{t-1}) / dt^2)^2 * dt
%        + 1/2 lambdaQDisc*sum w_j z_j^2 + 1/2 lambdaSDisc*zS^2
%   då   Q(T_j)/T_j = qbar_j - z_j + zS/T_j,   Q(T_j) = dt * sum_{s < T_j/dt} f_s
% med qbar_j = R(T_j)/T_j - ln(F_j/S)/T_j (ekv 18) och g = par.gQ.
% w_j = vikt per kontrakt, samma som splinen: fut.w om fältet finns, annars
% futWeights(fut, par).
% Konvext QP med bara likhetsvillkor -> glest KKT-system, löst med "\".
% Kurvan har en terminsränta per dag fram till sista kontraktets förfall.
%
% Indata:
%   fut   struct med F (nq x 1) och T (nq x 1, stigande), isDec, valfritt w
%   S     spotpris
%   Rfut  nq x 1, R(T_j) från steg 1
%   par   använder lambdaQDisc, lambdaSDisc, gQ, futWeights
% Utdata:
%   curve  struct med fälten f (n x 1) och dt, se discIntegral
%   z      nq x 1 fel i yield-enheter
%   zS     spotfel

dt = 1/365;
T = fut.T(:);
nq = numel(T);
M = round(T / dt);                              % förfall i dagar
n = M(end);
qbar = Rfut(:)./T - log(fut.F(:)/S)./T;         % ekv 18
if isfield(fut, 'w'), w = fut.w(:); else, w = futWeights(fut, par); end

% Krökning: f'*Hd*f = sum g_t * ((D2*f)_t / dt^2)^2 * dt
D2 = spdiags(ones(n-2, 1) * [1 -2 1], 0:2, n-2, n);
if isempty(par.gQ), g = ones(n-2, 1); else, g = par.gQ((1:n-2)' * dt); end
Hd = D2' * spdiags(g * dt / dt^4, 0, n-2, n-2) * D2;

% Q(T_j) = a_j'*f, a_j = dt för dagarna före förfallet
cols = arrayfun(@(m) 1:m, M, 'UniformOutput', false);
a = sparse(repelem(1:nq, M), [cols{:}], dt, nq, n);

% x = [f; z; zS]:  min 1/2 x'*G*x  då  A*x = b
G = blkdiag(2*Hd, par.lambdaQDisc*spdiags(w, 0, nq, nq), par.lambdaSDisc);
A = [a ./ T, speye(nq), sparse(-1./T)];
b = qbar;

% KKT: [G A'; A 0] [x; mu] = [0; b]. Krökningstermen ger element ~1/dt^3
% och villkoren ~dt, så systemet skalas symmetriskt (Ruiz) före lösningen:
% (Dc*KKT*Dc) y = Dc*rhs, sol = Dc*y. Lösningen ändras inte.
nx = n + nq + 1;
KKT = [G, A'; A, sparse(nq, nq)];
rhs = [zeros(nx, 1); b];
Dc = ones(nx + nq, 1);
for it = 1:10
  r = full(max(abs(KKT), [], 2));
  r(r == 0) = 1;
  s = 1 ./ sqrt(r);
  KKT = s .* KKT .* s';
  Dc = Dc .* s;
end
sol = Dc .* (KKT \ (Dc .* rhs));
curve.f = full(sol(1:n));
curve.dt = dt;
z  = sol(n+1:n+nq);
zS = sol(n+nq+1);
end
