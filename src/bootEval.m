function f = bootEval(curve, tau)
% BOOTEVAL Terminsräntan f(tau) för en kurva från bootstrap (för figurer).
%
% Motsvarar splineEval för splinen. f = curve.f(k) på [knots(k), knots(k+1)),
% platt efter sista knuten, samma konvention som bootIntegral.
% Byts interpoleringen ska bootIntegral och bootEval ändras tillsammans
% (testBootstrap/testEvalMatchesIntegral kontrollerar att de stämmer).
%
% Indata:
%   curve  struct från bootRateCurve eller bootConvYield (knots, f)
%   tau    m x 1 tidpunkter [år], tau >= 0
% Utdata:
%   f      m x 1

tau = tau(:);
n = numel(curve.f);
m = min(sum(tau >= curve.knots(1:n)', 2), n);       % intervall som tau ligger i
f = curve.f(m);
end
