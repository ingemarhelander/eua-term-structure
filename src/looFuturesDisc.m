function e = looFuturesDisc(day, Rfut, par)
% LOOFUTURESDISC Leave-one-out-prissättningsfel för futures med den diskretiserade kurvan (som looFutures).
%
% För j = 2..nq-1: ta bort kontrakt j, skatta fitConvYieldDisc på resten
% och prissätt kontrakt j (ekv 22-23):
%   e_j = ln F_j - ln F*_{-j}(T_j),  F* = S*exp(zS + R(T_j) - Q(T_j))
% Sista kontraktet tas aldrig bort, så dagsgriden är densamma som för hela
% dagen. Första och sista kontraktet utesluts inte (NaN), som i looFutures.
% Vikterna (futWeights) räknas på dagens alla kontrakt och behålls för de
% kvarvarande, som i looFutures.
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
  fut = struct('F', F(keep), 'T', T(keep), 'w', w(keep));
  [curve, ~, zS] = fitConvYieldDisc(fut, day.S, Rfut(keep), par);
  Q = discIntegral(curve, T(j));
  e(j) = log(F(j)) - (log(day.S) + zS + Rfut(j) - Q);
end
end
