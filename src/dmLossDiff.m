function d = dmLossDiff(errA, errB, T, edges)
% DMLOSSDIFF Daglig förlustdifferens per löptidsband (rapport ekv 24).
%
% d_t = medel_j( e_A(t,j)^2 - e_B(t,j)^2 ), för kontrakt/löptider j i
% bandet som har värde hos både metod A och B den dagen. NaN för
% band/dag utan sådana observationer.
%
% Indata:
%   errA, errB   K x n leave-one-out-fel (ln F eller ränta), NaN där
%                saknas eller exkluderat
%   T            K x n eller 1 x n löptid [år] (sänds mot errA/errB)
%   edges        1 x (nBand+1) bandgränser [år], t.ex. [0 1 3 5]
% Utdata:
%   d            K x nBand

ok = ~isnan(errA) & ~isnan(errB);
L = errA.^2 - errB.^2;
nB = numel(edges) - 1;
d = nan(size(errA, 1), nB);
for b = 1:nB
  in = ok & T >= edges(b) & T < edges(b+1);
  cnt = sum(in, 2);
  Lb = L; Lb(~in) = 0;
  d(cnt > 0, b) = sum(Lb(cnt > 0, :), 2) ./ cnt(cnt > 0);
end
end
