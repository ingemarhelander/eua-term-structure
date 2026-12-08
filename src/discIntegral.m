function I = discIntegral(curve, T)
% DISCINTEGRAL int_0^T f för en diskretiserad kurva (en terminsränta per dag).
%
% f = curve.f(s+1) på [s*dt, (s+1)*dt), så integralen är exakt även mellan
% dagarna. T efter sista dagen extrapoleras med den sista terminsräntan
% (platt). Motsvarar splineIntegral(sp, T) * xi för splinen.
%
% Indata:
%   curve  struct från fitRateCurveDisc (f, dt)
%   T      m x 1 tidpunkter [år], T >= 0
% Utdata:
%   I      m x 1, R(T)

T = T(:);
f = curve.f(:);
n = numel(f);
cum = [0; curve.dt * cumsum(f)];                    % int_0^(s*dt) f
s = min(floor(T / curve.dt + 1e-9), n - 1);         % dagen som T ligger i (avrundningsskydd)
I = cum(s + 1) + f(s + 1) .* (T - s * curve.dt);
end
