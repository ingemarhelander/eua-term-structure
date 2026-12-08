function I = bootIntegral(curve, T)
% BOOTINTEGRAL int_0^T f för en styckvis konstant kurva från bootstrap.
%
% f = curve.f(k) på intervallet [knots(k), knots(k+1)), så int_0^T f är
% linjär mellan knutarna. T efter sista knuten extrapoleras med den sista
% terminsräntan (platt). Motsvarar splineIntegral(sp, T) * xi för splinen.
%
% Indata:
%   curve  struct från bootRateCurve eller bootConvYield (knots, f)
%   T      m x 1 tidpunkter [år], T >= 0
% Utdata:
%   I      m x 1, R(T) för räntekurvan, Q(T) för convenience yield

T = T(:);
n = numel(curve.f);
cum = [0; cumsum(curve.f .* diff(curve.knots))];   % int_0^knots(k) f
m = min(sum(T >= curve.knots(1:n)', 2), n);         % intervall som T ligger i
I = cum(m) + curve.f(m) .* (T - curve.knots(m));
end
