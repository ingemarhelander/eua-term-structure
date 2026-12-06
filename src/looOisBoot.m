function e = looOisBoot(ois)
% LOOOISBOOT Leave-one-out-fel för OIS med bootstrap (som looOis, rapport ekv 20).
%
% För i = 2..nO-1: ta bort OIS i (och dess knut), bootstrappa kurvan ur
% resten och beräkna swapräntan för OIS i enligt ekv 15:
%   e_i = K_i - (D(t0) - D(tN)) / sum(delta .* D(tPay))
% Första och sista OIS utesluts inte (NaN), som i looOis.
%
% Indata:
%   ois   day.ois från selectDay
% Utdata:
%   e     nO x 1 fel i ränta (decimalform)

nO = numel(ois.K);
e = nan(nO, 1);
for i = 2:nO-1
  keep = [1:i-1, i+1:nO];
  sub = struct('K', ois.K(keep), 'T', ois.T(keep), 'sched', ois.sched(keep));
  curve = bootRateCurve(sub);
  s = ois.sched(i);
  D = exp(-bootIntegral(curve, [s.t0; s.tPay]));
  e(i) = ois.K(i) - (D(1) - D(end)) / sum(s.delta .* D(2:end));
end
end
