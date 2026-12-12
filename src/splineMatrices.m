function sp = splineMatrices(knots, gFun)
% SPLINEMATRICES Matriser för en kubisk spline på f (rapport 4.2).
%
% På intervall k (k = 0..n-1): f(tau) = a_k + b_k s + c_k s^2 + d_k s^3,
% s = tau - kappa_k. Koefficienterna ordnas xi = [a_0 b_0 c_0 d_0 a_1 ...]'.
%
% Indata:
%   knots  (n+1) x 1, stigande, knots(1) = 0
%   gFun   valfri vikt g på f''^2 som funktion av tau (vektoriserad), t.ex.
%          LSExp @(tau) 4.^min(tau - 2, 0) (Blomvall 2017). [] = ettor.
%          h(xi) = int g(tau) f''(tau)^2 dtau integreras numeriskt per
%          intervall, så vikten får variera inom ett intervall.
% Utdata:
%   sp.knots  (n+1) x 1
%   sp.n      antal intervall
%   sp.Delta  n x 1 intervallängder
%   sp.H      4n x 4n krökningsmatris, h(xi) = xi'*H*xi            (ekv 13)
%   sp.Aeq    kontinuitet i f, f', f'' samt f'(sista knuten) = 0

knots = knots(:);
n = numel(knots) - 1;
D = diff(knots);
% Viktade moment m(k, j+1) = int_0^D(k) g(kappa_k + s) s^j ds, j = 0, 1, 2.
% f'' = 2c + 6ds, så int g f''^2 = [c d] * [4m0 12m1; 12m1 36m2] * [c d]'.
if nargin < 2 || isempty(gFun)
  m = [D, D.^2/2, D.^3/3];
else
  m = zeros(n, 3);
  for k = 1:n
    for j = 0:2
      m(k, j+1) = integral(@(s) gFun(knots(k) + s) .* s.^j, 0, D(k), ...
                           'RelTol', 1e-10, 'AbsTol', 1e-14);
    end
  end
end

H = zeros(4*n);
Aeq = zeros(3*(n-1), 4*n);
for k = 1:n
  i = 4*k - 3;                                       % index för a_k
  H(i+2:i+3, i+2:i+3) = [ 4*m(k,1) 12*m(k,2);       % block för (c_k, d_k)
                         12*m(k,2) 36*m(k,3)];
  if k < n                                           % knut mellan k och k+1
    r = 3*k - 2;
    Aeq(r,   i:i+4)           = [1 D(k) D(k)^2 D(k)^3 -1];  % f
    Aeq(r+1, [i+1:i+3, i+5])  = [1 2*D(k) 3*D(k)^2 -1];     % f'
    Aeq(r+2, [i+2:i+3, i+6])  = [1 3*D(k) -1];              % f''/2
  end
end

% Sätt derivatan till noll vid den sista knuten.
Aend = zeros(1, 4*n);
Aend(4*n-2:4*n) = [1, 2*D(end), 3*D(end)^2];
Aeq = [Aeq; Aend];

sp = struct('knots', knots, 'n', n, 'Delta', D, 'H', H, 'Aeq', Aeq);
end
