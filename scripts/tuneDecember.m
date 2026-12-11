%% tuneDecember.m - December-viktningen i steg 2: välj wND, exponent b och straffen lambdaQ, lambdaS
% Kan köras från vilken mapp som helst (ca 15-30 min med 14 kärnor). Figurer: plotting/plotDecember.m
%
% Profil (vikt på yield-felet z_j = e_j/T_j, normerad per dag till geometriskt medel 1):
%   w_j = T_j^b * (1 om decemberkontrakt, annars wND)
% b = 0, wND = 1 är lika vikter i yield. Den bästa profilen på valperioden förs in
% i config.m (par.futWeights). Vikten på prisfelet e_j (ln F) är w_j/T_j^2.
%
% Kriterium: leave-one-out-RMSE i ln F (ekv 23), dvs. prisfelet. Val på
% valperioden (var par.looStepF:e dag), utvärdering på alla dagar efter par.trainEnd.
% lambdaS går upp till 1e8 eftersom tuneWeightsFut valde 1e6 = kanten av sitt rutnät.

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end

valDays  = find(data.dates <= par.trainEnd);
valDays  = valDays(1:par.looStepF:end)';
evalDays = find(data.dates > par.trainEnd)';
gridQ = 10.^(0.5:0.25:4);
gridS = 10.^(2:8);
gridW = [0.03 0.05 0.1 0.15 0.2 0.3 0.4 0.5 0.7 1 1.5 2 3];   % wND
gridB = [0 0.5 1 1.5];                                         % b
nQ = numel(gridQ); nS = numel(gridS); nW = numel(gridW); nB = numel(gridB);

normGeo = @(w) w(:) / exp(mean(log(w(:))));
W = cell(1, nW*nB);                          % profil p = iw + (ib-1)*nW
for ib = 1:nB
  for iw = 1:nW
    b = gridB(ib); wnd = gridW(iw);
    W{iw + (ib-1)*nW} = @(f) normGeo(f.T(:).^b .* (f.isDec(:) + wnd*~f.isDec(:)));
  end
end
nP = numel(W);
rmse = @(e) 1e4*sqrt(mean(e.^2, 1, 'omitnan'));
fprintf('%d profiler x %d lambdaQ x %d lambdaS, %d valdagar\n', nP, nQ, nS, numel(valDays));

%% Valperioden: hela rutnätet
tic;
[eV, iV] = looFutGrid(data, valDays, par, gridQ, gridS, W);
fprintf('Valperioden klar på %.0f s\n', toc);
scoreV  = reshape(rmse(eV), nQ, nS, nW, nB);              % ln F [bp]
scoreVy = reshape(rmse(eV ./ iV.T), nQ, nS, nW, nB);      % yield [bp], för jämförelse
bestV = squeeze(min(min(scoreV, [], 1), [], 2));          % nW x nB
lamQ = zeros(nW, nB); lamS = lamQ;
for p = 1:nP
  [iw, ib] = ind2sub([nW, nB], p);
  Sk = scoreV(:, :, iw, ib); [~, i] = min(Sk(:)); [q, s] = ind2sub([nQ, nS], i);
  lamQ(iw, ib) = gridQ(q); lamS(iw, ib) = gridS(s);
end
[~, i] = min(bestV(:)); [wBest, bBest] = ind2sub([nW, nB], i);
iEqW = find(gridW == 1); iEqB = find(gridB == 0);         % lika vikter
iCfB = bBest; iCfW = wBest;                               % vald profil (till config.m)
fprintf('Bäst på valperioden: b = %g, wND = %g, lambdaQ = %.3g, lambdaS = %.0e, %.3f bp\n', ...
        gridB(bBest), gridW(wBest), lamQ(wBest, bBest), lamS(wBest, bBest), bestV(wBest, bBest));

%% Utvärderingsperioden: varje profil med sina lambda från valperioden
tic;
[eE, iE] = looFutGrid(data, evalDays, par, lamQ(:)', lamS(:)', W, true);
fprintf('Utvärderingsperioden klar på %.0f s\n', toc);
scoreE  = reshape(rmse(eE), nW, nB);
scoreEy = reshape(rmse(eE ./ iE.T), nW, nB);
pEq = iEqW + (iEqB-1)*nW; pCf = iCfW + (iCfB-1)*nW;
dmE = nan(nW, nB); pvE = dmE;                              % DM mot lika vikter
for p = 1:nP
  if p ~= pEq, [dmE(p), pvE(p)] = dmTest(eE(:, p), eE(:, pEq), iE); end
end

%% Straffen lambdaQ x lambdaS för config.m-profilen, även på utvärderingsperioden
tic;
[eL, iL] = looFutGrid(data, evalDays, par, gridQ, gridS, W(pCf));
lamE = reshape(rmse(eL), nQ, nS);
fprintf('Straffrutnät på utvärderingsperioden klart på %.0f s\n', toc);

%% Sammanfattning
fprintf('\nLOO-RMSE ln F [bp], lambda valda på valperioden för varje profil\n');
fprintf('%-6s %-6s %9s %9s %9s %9s %7s %7s\n', 'b', 'wND', 'lambdaQ', 'lambdaS', 'valper', 'utvärd', 'DM', 'p');
for ib = 1:nB
  for iw = 1:nW
    fprintf('%-6g %-6g %9.3g %9.0e %9.3f %9.3f %7.2f %7.3f\n', gridB(ib), gridW(iw), lamQ(iw, ib), ...
            lamS(iw, ib), bestV(iw, ib), scoreE(iw, ib), dmE(iw, ib), pvE(iw, ib));
  end
end
fprintf('DM < 0: bättre än lika vikter (b = 0, wND = 1) på utvärderingsperioden.\n');

save(fullfile(par.resultsDir, 'december.mat'), 'par', 'gridQ', 'gridS', 'gridW', 'gridB', ...
     'scoreV', 'scoreVy', 'bestV', 'lamQ', 'lamS', 'scoreE', 'scoreEy', 'dmE', 'pvE', ...
     'eE', 'iE', 'lamE', 'wBest', 'bBest', 'iEqW', 'iEqB', 'iCfW', 'iCfB', 'valDays', 'evalDays');

function [stat, p] = dmTest(e1, e2, info)
% Diebold-Mariano på daglig MSE i ln F, Newey-West-varians
[~, ~, id] = unique(info.day);
L1 = accumarray(id, e1.^2, [], @(x) mean(x, 'omitnan'));
L2 = accumarray(id, e2.^2, [], @(x) mean(x, 'omitnan'));
d = L1 - L2; d = d(~isnan(d));
N = numel(d); h = floor(4*(N/100)^(2/9));
dc = d - mean(d); s = sum(dc.^2)/N;
for j = 1:h, s = s + 2*(1 - j/(h + 1)) * sum(dc(1+j:end).*dc(1:end-j))/N; end
stat = mean(d) / sqrt(s/N);
p = erfc(abs(stat)/sqrt(2));
end
