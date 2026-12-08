function e = looFuturesBoot(day, Rfut)
% LOOFUTURESBOOT Leave-one-out-prissättningsfel för futures med bootstrap (som looFutures).
%
% För j = 2..nq-1: ta bort kontrakt j (och dess knut), bootstrappa Q ur
% resten och prissätt kontrakt j (ekv 22-23):
%   e_j = ln F_j - ln F*_{-j}(T_j),  F* = S*exp(R(T_j) - Q(T_j))
% Q(T_j) interpoleras då linjärt mellan grannarna j-1 och j+1, så ln S tar
% ut sig och e_j beror bara på y = ln F - R för de tre kontrakten.
% Första och sista kontraktet utesluts inte (NaN), som i looFutures.
%
% Indata:
%   day   från selectDay (använder S, fut.F, fut.T)
%   Rfut  nq x 1, R(T_j)
% Utdata:
%   e     nq x 1 fel i ln F (NaN för första och sista)

F = day.fut.F;
T = day.fut.T;
nq = numel(T);
e = nan(nq, 1);
for j = 2:nq-1
  keep = [1:j-1, j+1:nq];
  fut = struct('F', F(keep), 'T', T(keep));
  curve = bootConvYield(fut, day.S, Rfut(keep));
  Q = bootIntegral(curve, T(j));
  e(j) = log(F(j)) - (log(day.S) + Rfut(j) - Q);
end
end
