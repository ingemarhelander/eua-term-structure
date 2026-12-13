function [curve, z, zS] = fitConvYield(fut, S, Rfut, par, knots)
% FITCONVYIELD Steg 2: convenience yield-kurvan f_q ur futures (rapport 4.4).
%
% Implicit yield (ekv 18):  qbar_j = R(T_j)/T_j - ln(F_j/S)/T_j
% Problem (ekv 19 med spotfel):
%   min  xi'*H*xi + 1/2 lambdaQ*sum w_j z_j^2 + 1/2 lambdaS*zS^2
%   då   Aeq*xi = 0
%        (1/T_j) * L(T_j)*xi = qbar_j - z_j + zS/T_j,  j = 1..nq
% zS = proportionellt fel i spotpriset (sant spotpris = S*exp(zS)).
% w_j = vikt per kontrakt: fut.w om fältet finns, annars futWeights(fut, par).
% Konvext QP med bara likhetsvillkor -> lös KKT-systemet med "\".
% Knutar i 0 och i futures förfall om inget annat anges (se convYieldKnots).
% Kräver minst två kontrakt.
%
% Indata:
%   fut    struct med F (nq x 1) och T (nq x 1, stigande), isDec, valfritt w
%   S      spotpris
%   Rfut   nq x 1, R(T_j) från steg 1
%   par    använder lambdaQ, lambdaS, gQ, futWeights
%   knots  (valfri) knutar, stigande, knots(1) = 0. Standard [0; T]
% Utdata:
%   curve  struct med fälten sp, xi
%   z      nq x 1 fel i yield-enheter
%   zS     spotfel

T = fut.T(:);
nq = numel(T);
if nargin < 5, knots = [0; T]; end
sp = splineMatrices(knots, par.gQ);
nX = 4*sp.n;
nC = size(sp.Aeq, 1);
qbar = Rfut(:)./T - log(fut.F(:)/S)./T;                      % ekv 18
if isfield(fut, 'w'), w = fut.w(:); else, w = futWeights(fut, par); end

% x = [xi; z; zS]:  min 1/2 x'*G*x  då  A*x = b
G = blkdiag(2*sp.H, par.lambdaQ*diag(w), par.lambdaS);
A = [sp.Aeq,                      zeros(nC, nq+1);
     splineIntegral(sp, T) ./ T,  eye(nq),  -1./T];
b = [zeros(nC, 1); qbar];

% KKT: [G A'; A 0] [x; mu] = [0; b]
sol = [G, A'; A, zeros(nC+nq)] \ [zeros(nX+nq+1, 1); b];

curve.sp = sp;
curve.xi = sol(1:nX);
z  = sol(nX+1:nX+nq);
zS = sol(nX+nq+1);
end
