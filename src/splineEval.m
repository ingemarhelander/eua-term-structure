function f = splineEval(sp, xi, tau)
% SPLINEEVAL Beräknar splinen f(tau) (för figurer och tester).
%
% Indata:
%   sp   struct från splineMatrices
%   xi   4n x 1 koefficienter
%   tau  m x 1 tidpunkter [år], tau >= 0
% Utdata:
%   f    m x 1

tau = tau(:);
m = min(sum(tau >= sp.knots(1:end-1)', 2), sp.n);    % intervall som tau ligger i
s = tau - sp.knots(m);
C = reshape(xi, 4, [])';                             % rad k = [a_k b_k c_k d_k]
f = sum(C(m, :) .* s.^(0:3), 2);
end
