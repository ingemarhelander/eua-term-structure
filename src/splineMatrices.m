function sp = splineMatrices(knots, gFun)
% SPLINEMATRICES Matriser för en kubisk spline på f (rapport 4.2).
%
% På intervall k (k = 0..n-1): f(tau) = a_k + b_k s + c_k s^2 + d_k s^3,
% s = tau - kappa_k. Koefficienterna ordnas xi = [a_0 b_0 c_0 d_0 a_1 ...]'.
%
% Indata:
%   knots  (n+1) x 1, stigande, knots(1) = 0
%   gFun   valfri vikt på f''^2 som funktion av tau, t.ex.
%          @(tau) exp(-max(2 - tau, 0)) för lägre vikt de två första åren.
%          Vikten sätts konstant per intervall (värdet i mitten). [] = ettor.
% Utdata:
%   sp.knots  (n+1) x 1
%   sp.n      antal intervall
%   sp.Delta  n x 1 intervallängder
%   sp.H      4n x 4n krökningsmatris, h(xi) = xi'*H*xi            (ekv 13)
%   sp.Aeq    3(n-1) x 4n kontinuitet i f, f', f'', Aeq*xi = 0    (ekv 12)

knots = knots(:);
n = numel(knots) - 1;
D = diff(knots);
if nargin < 2 || isempty(gFun)
  g = ones(n, 1);
else
  g = gFun((knots(1:n) + knots(2:end)) / 2);
end

H = zeros(4*n);
Aeq = zeros(3*(n-1), 4*n);
for k = 1:n
  i = 4*k - 3;                                       % index för a_k
  H(i+2:i+3, i+2:i+3) = g(k) * [4*D(k)    6*D(k)^2;  % block för (c_k, d_k)
                                6*D(k)^2 12*D(k)^3];
  if k < n                                           % knut mellan k och k+1
    r = 3*k - 2;
    Aeq(r,   i:i+4)           = [1 D(k) D(k)^2 D(k)^3 -1];  % f
    Aeq(r+1, [i+1:i+3, i+5])  = [1 2*D(k) 3*D(k)^2 -1];     % f'
    Aeq(r+2, [i+2:i+3, i+6])  = [1 3*D(k) -1];              % f''/2
  end
end

sp = struct('knots', knots, 'n', n, 'Delta', D, 'H', H, 'Aeq', Aeq);
end
