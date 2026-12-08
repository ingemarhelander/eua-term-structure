function e = looOisDisc(ois, par, ampl, f0)
% LOOOISDISC Leave-one-out-fel för OIS med den diskretiserade kurvan (som looOis, ekv 20).
%
% För i = 2..nO-1: ta bort OIS i, skatta fitRateCurveDisc på resten och
% beräkna swapräntan för OIS i enligt ekv 15:
%   e_i = K_i - (D(t0) - D(tN)) / sum(delta .* D(tPay))
% Sista OIS tas aldrig bort, så dagsgriden är densamma som för hela dagen.
% Första och sista OIS utesluts inte (NaN), som i looOis.
%
% Indata:
%   ois   day.ois från selectDay
%   par   inställningar
%   ampl  struct från discAmplInit
%   f0    startvärde, t.ex. hela dagens kurva (valfritt, [] = platt)
% Utdata:
%   e     nO x 1 fel i ränta (decimalform)

if nargin < 4, f0 = []; end
nO = numel(ois.K);
e = nan(nO, 1);
for i = 2:nO-1
  keep = [1:i-1, i+1:nO];
  sub = struct('K', ois.K(keep), 'T', ois.T(keep), 'sched', ois.sched(keep));
  curve = fitRateCurveDisc(sub, par, f0, ampl);
  s = ois.sched(i);
  D = exp(-discIntegral(curve, [s.t0; s.tPay]));
  e(i) = ois.K(i) - (D(1) - D(end)) / sum(s.delta .* D(2:end));
end
end
