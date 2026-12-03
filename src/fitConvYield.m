function [curve, z, zS] = fitConvYield(fut, S, Rfut, par)
% FITCONVYIELD Steg 2: convenience yield-kurvan f_q ur futures (rapport 4.4).
%
% Implicit yield (ekv 18):  qbar_j = R(T_j)/T_j - ln(F_j/S)/T_j
% Problem (ekv 19 med spotfel):
%   min  xi'*H*xi + 1/2 lambdaQ*z'*z + 1/2 lambdaS*zS^2
%   då   Aeq*xi = 0
%        (1/T_j) * L(T_j)*xi = qbar_j - z_j + zS/T_j,  j = 1..nq
% zS = proportionellt fel i spotpriset (sant spotpris = S*exp(zS)).
% Konvext QP med bara likhetsvillkor -> lös KKT-systemet med "\".
% Knutar i 0 och i futures förfall.
%
% Indata:
%   fut   day.fut från selectDay (F, T)
%   S     spotpris
%   Rfut  nq x 1, R(T_j) från steg 1
%   par   använder lambdaQ, lambdaS, gQ
% Utdata:
%   curve  struct med fälten sp, xi
%   z      nq x 1 fel i yield-enheter
%   zS     spotfel

error('Not implemented');
end
