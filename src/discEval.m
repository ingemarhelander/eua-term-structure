function f = discEval(curve, tau)
% DISCEVAL Terminsräntan f(tau) för en diskretiserad kurva (för figurer).
%
% Motsvarar splineEval för splinen. f = curve.f(s+1) på [s*dt, (s+1)*dt),
% platt efter sista dagen, samma konvention som discIntegral.
%
% Indata:
%   curve  struct från fitRateCurveDisc (f, dt)
%   tau    m x 1 tidpunkter [år], tau >= 0
% Utdata:
%   f      m x 1

s = min(floor(tau(:) / curve.dt + 1e-9), numel(curve.f) - 1);
f = curve.f(s + 1);
f = f(:);
end
