function e = looOis(ois, par, ampl)
% LOOOIS Leave-one-out-fel för OIS (rapport ekv 20), för val av lambdaR.
%
% För i = 2..nO-1: ta bort OIS i (och dess knut), skatta fitRateCurve på
% resten och beräkna swapräntan för OIS i enligt ekv 15:
%   e_i = K_i - (D(t0) - D(tN)) / sum(delta .* D(tPay))
% Startvärde är en platt kurva, eftersom knutarna skiljer sig från hela
% dagens kurva. Första och sista OIS utesluts inte (NaN).
%
% Indata:
%   ois   day.ois från selectDay
%   par   inställningar
%   ampl  struct från amplInit
% Utdata:
%   e     nO x 1 fel i ränta (decimalform)

nO = numel(ois.K);
e = nan(nO, 1);
for i = 2:nO-1
  keep = [1:i-1, i+1:nO];
  sub = struct('K', ois.K(keep), 'T', ois.T(keep), 'sched', ois.sched(keep));
  curve = fitRateCurve(sub, par, [], ampl);
  s = ois.sched(i);
  D = exp(-splineIntegral(curve.sp, [s.t0; s.tPay]) * curve.xi);
  e(i) = ois.K(i) - (D(1) - D(end)) / sum(s.delta .* D(2:end));
end
end
