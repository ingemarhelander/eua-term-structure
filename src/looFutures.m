function e = looFutures(day, Rfut, par)
% LOOFUTURES Leave-one-out-prissättningsfel för futures (rapport ekv 21-23).
%
% För j = 2..nq-1: ta bort kontrakt j, skatta fitConvYield på resten och
% prissätt kontrakt j. Med par.knotsQ = 'futures' försvinner även kontraktets
% knut, med 'ois' är knutarna desamma för alla j (se convYieldKnots).
% Första och sista kontraktet utesluts inte (NaN), eftersom kurvan då
% skulle extrapoleras.
%   e_j = ln F_j - ln F*_{-j}(T_j),  F* = S*exp(zS + R(T_j) - Q(T_j))
% Felet i yield-enheter (ekv 21) är e_j / T_j. Vikterna (futWeights) räknas
% på dagens alla kontrakt och behålls för de kvarvarande, som i looFutGrid.
%
% Indata:
%   day     från selectDay (använder S, fut.F, fut.T, fut.isDec)
%   Rfut    nq x 1, R(T_j)
%   par     inställningar
% Utdata:
%   e       nq x 1 fel i ln F (NaN för första och sista)

F = day.fut.F;
T = day.fut.T;
nq = numel(T);
e = nan(nq, 1);
w = futWeights(day.fut, par);
for j = 2:nq-1
  keep = [1:j-1, j+1:nq];
  dayJ = day;
  dayJ.fut = struct('F', F(keep), 'T', T(keep), 'w', w(keep));
  [curve, ~, zS] = fitConvYield(dayJ.fut, day.S, Rfut(keep), par, convYieldKnots(dayJ, par));
  Q = splineIntegral(curve.sp, T(j)) * curve.xi;
  e(j) = log(F(j)) - (log(day.S) + zS + Rfut(j) - Q);
end
end
