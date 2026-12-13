function prob = rateProblem(ois, gR)
% RATEPROBLEM Bygger matriserna för steg 1 en gång, för solveRateGN.
%
% Samma problem som fitRateCurve (rateSpline.mod), men matriserna beror
% bara på dagens OIS (knutar och betalningar), inte på lambdaR eller vikterna.
% Byggs de en gång kan många (lambdaR, w) lösas billigt med solveRateGN,
% t.ex. i tuneWeightsOis.
%
% Indata:
%   ois  day.ois från selectDay (K, T, sched)
%   gR   vikt på f''^2 (par.gR), [] = ettor
% Utdata:
%   prob.sp     struct från splineMatrices
%   prob.L      nP x 4n, int_0^t f = L*xi i alla tidpunkter
%   prob.delta  nP x 1, periodlängd (0 för starttiden)
%   prob.i0     nO x 1, index för starttiden t0
%   prob.iN     nO x 1, index för sista betalningen
%   prob.Asum   nO x nP, annuiteten A_i = Asum(i,:)*D (delta på OIS i:s betalningar)
%   prob.K     nO x 1, noterade räntor
%   prob.T      nO x 1, löptider

nO = numel(ois.K);
sp = splineMatrices([0; ois.T], gR);
t = []; delta = [];
i0 = zeros(nO, 1); iN = i0;
for i = 1:nO
  s = ois.sched(i);
  i0(i) = numel(t) + 1;
  t = [t; s.t0; s.tPay];                        %#ok<AGROW>
  delta = [delta; 0; s.delta];                  %#ok<AGROW>
  iN(i) = numel(t);
end
% Annuitetsmatris: A_i = sum(delta .* D) över OIS i:s betalningar
nP = numel(t);
Asum = zeros(nO, nP);
for i = 1:nO
  Asum(i, i0(i)+1:iN(i)) = delta(i0(i)+1:iN(i))';
end
prob = struct('sp', sp, 'L', splineIntegral(sp, t), 'delta', delta, ...
              'i0', i0, 'iN', iN, 'Asum', Asum, 'K', ois.K(:), 'T', ois.T(:));
end
