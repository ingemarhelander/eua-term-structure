function L = splineIntegral(sp, T)
% SPLINEINTEGRAL Linjär avbildning från koefficienter till int_0^T f (rapport ekv 14).
%
% int_0^T f dtau = L(i,:) * xi för varje T(i). T efter sista knuten
% extrapoleras med det sista polynomet.
%
% Indata:
%   sp  struct från splineMatrices
%   T   m x 1 tidpunkter [år], T >= 0
% Utdata:
%   L   m x 4n

T = T(:);
L = zeros(numel(T), 4*sp.n);
m = min(sum(T >= sp.knots(1:end-1)', 2), sp.n);      % intervall som T ligger i
for i = 1:numel(T)
  x = [sp.Delta(1:m(i)-1); T(i) - sp.knots(m(i))];   % hela intervall + sista biten
  for k = 1:m(i)
    L(i, 4*k-3:4*k) = x(k).^(1:4) ./ (1:4);          % I_k(x), ekv 14
  end
end
end
