function [xi, z, ok] = solveRateGN(prob, E, xi0)
% SOLVERATEGN Steg 1 i MATLAB med Gauss-Newton, utan AMPL.
%
% Samma optimeringsproblem som fitRateCurve (rateSpline.mod). Felet z
% beror bara på kurvan, z_i = K_i - s_i(xi), där s_i är modellens
% swapränta (ekv 15). Sätts det in blir problemet
%   min  xi'*H*xi + 1/2 sum E_i*(K_i - s_i(xi))^2   då  Aeq*xi = 0,
% minsta kvadrat med linjära villkor. Varje iteration löser ett KKT-system
% med Gauss-Newton-approximationen av Hessianen och backar steget tills
% målfunktionen minskar. Stationär punkt = samma lösning som IPOPT.
% Används för att snabbt prova många (lambdaR, w), se tuneWeightsOis.
%
% Indata:
%   prob  från rateProblem
%   E     nO x 1 straffvikter, lambdaR * w
%   xi0   startvärde, [] = platt kurva på medelräntan
% Utdata:
%   xi    4n x 1 koefficienter
%   z     nO x 1 fel i ränta (decimalform), som fitRateCurve
%   ok    true om metoden konvergerade

sp = prob.sp;
nX = 4*sp.n;
nC = size(sp.Aeq, 1);
if numel(xi0) ~= nX
  xi0 = kron(ones(sp.n, 1), [mean(prob.K); 0; 0; 0]);
end
E = E(:);
H2 = 2*sp.H;
KKT0 = [zeros(nX), sp.Aeq'; sp.Aeq, zeros(nC)];

xi = xi0;
[r, J] = residual(prob, xi);
phi = xi'*sp.H*xi + 0.5*sum(E.*r.^2);
ok = false;
for it = 1:100
  g = H2*xi + J'*(E.*r);                       % gradient
  B = H2 + J'*(E.*J);                          % Gauss-Newton-Hessian
  KKT = KKT0; KKT(1:nX, 1:nX) = B;
  sol = KKT \ [-g; -sp.Aeq*xi];
  dx = sol(1:nX);
  step = 1;
  while true                                   % backa tills målfunktionen minskar
    xn = xi + step*dx;
    rn = residual(prob, xn);
    phin = xn'*sp.H*xn + 0.5*sum(E.*rn.^2);
    if phin <= phi + 1e-4*step*(g'*dx) || step < 1e-8, break; end
    step = step/2;
  end
  xi = xn;
  [r, J] = residual(prob, xi);
  phiOld = phi; phi = phin;
  if norm(step*dx, inf) < 1e-12 || abs(phiOld - phi) <= 1e-15*max(abs(phi), 1e-30)
    ok = true;
    break
  end
end
z = r;
end

function [r, J] = residual(prob, xi)
% r_i = K_i - s_i, s_i = (D(t0) - D(tN)) / A_i, A_i = sum(delta .* D(tPay))
D = exp(-prob.L*xi);
A = prob.Asum*D;
num = D(prob.i0) - D(prob.iN);
s = num ./ A;
r = prob.K - s;
if nargout > 1
  dD = -D .* prob.L;                           % dD/dxi, nP x nX
  dA = prob.Asum*dD;
  dnum = dD(prob.i0, :) - dD(prob.iN, :);
  J = -(dnum.*A - num.*dA) ./ A.^2;            % dr/dxi = -ds/dxi
end
end
