function sp = splineMatrices(knots, g)
% SPLINEMATRICES Matriser för en kubisk spline på f (rapport 4.2).
%
% På intervall k (k = 0..n-1): f(tau) = a_k + b_k s + c_k s^2 + d_k s^3,
% s = tau - kappa_k. Koefficienterna ordnas xi = [a_0 b_0 c_0 d_0 a_1 ...]'.
%
% Indata:
%   knots  (n+1) x 1, stigande, knots(1) = 0
%   g      n x 1 vikt på f''^2 per intervall (valfri, [] = ettor)
% Utdata:
%   sp.knots  (n+1) x 1
%   sp.n      antal intervall
%   sp.Delta  n x 1 intervallängder
%   sp.H      4n x 4n krökningsmatris, h(xi) = xi'*H*xi            (ekv 13)
%   sp.Aeq    3(n-1) x 4n kontinuitet i f, f', f'', Aeq*xi = 0    (ekv 12)

error('Not implemented');
end
