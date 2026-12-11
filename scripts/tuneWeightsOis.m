%% tuneWeightsOis.m - Val av lambdaR och bandvikter w för steg 1 med leave-one-out på OIS
% Kan köras från vilken mapp som helst. Som steg 1 i tuneLambda, men söker
% också över vikterna w per löptidsband (par.oisBands), samma för alla dagar:
%   E_i = lambdaR * w(band för OIS i),  w = 1 för sista bandet (normering,
%   annars kan w skalas upp och lambdaR ned utan att något ändras).
% Kriterium: oviktad RMSE för leave-one-out-felen (ekv 20) i bp, samma för
% alla vikter. Löses med solveRateGN (MATLAB, Gauss-Newton) i stället för
% AMPL, samma lösning men ca 60 ggr snabbare, och parfor över dagarna (src/looOisGrid.m).
% Matriserna byggs en gång per dag och utelämnad OIS, sedan löses alla
% (lambdaR, w) med varmstart längs lambda-rutnätet.
% Utvärderar också bästa valet och config.m-valet på testperioden.

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end

% Rutnät från config.m (w för sista bandet = 1)
gridL = par.gridWR;                     % lambdaR
gridW = par.gridW;                      % w för övriga band
nB = numel(par.oisBands) + 1;           % antal band
[Wc{1:nB-1}] = ndgrid(gridW);
W = [cell2mat(cellfun(@(x) x(:), Wc, 'UniformOutput', false)), ones(numel(Wc{1}), 1)];
nW = size(W, 1); nL = numel(gridL);
fprintf('%d lambda x %d viktprofiler = %d kombinationer\n', nL, nW, nL*nW);

trainDays = find(data.dates <= par.trainEnd);
trainDays = trainDays(1:par.looStep:end)';
testDays = find(data.dates > par.trainEnd);
testDays = testDays(1:par.looStep:end)';
fprintf('%d träningsdagar, %d testdagar\n', numel(trainDays), numel(testDays));

% Viktprofil för en rad i W: w_i = W(band för OIS i)
edges = [0, par.oisBands, inf];
bandW = @(Wrow) @(o) reshape(Wrow(discretize(o.T(:), edges)), [], 1);
wFun = arrayfun(@(j) bandW(W(j, :)), 1:nW, 'UniformOutput', false);

%% Leave-one-out på träningsdagarna
tic;
[eTrain, ~, nFail] = looOisGrid(data, trainDays, par, gridL, wFun);
fprintf('Klart på %.0f s (%d lösningar konvergerade inte)\n', toc, nFail);
rmse = reshape(sqrt(mean(eTrain.^2, 1, 'omitnan')), nL, nW);   % lambda x profil
[best, ib] = min(rmse(:));
[iL, iW] = ind2sub(size(rmse), ib);

%% Resultat
bandName = arrayfun(@(b) bandLabel(par.oisBands, b), 1:nB, 'UniformOutput', false);
fprintf('\nBästa: lambdaR = %.1e, w = [%s]  (%s)  RMSE %.3f bp\n', gridL(iL), ...
        num2str(W(iW, :), '%.3g '), strjoin(bandName, ', '), 1e4*best);
iW1 = find(all(W == 1, 2));
[b1, iL1] = min(rmse(:, iW1));
fprintf('Lika vikter: bästa lambdaR = %.1e, RMSE %.3f bp\n', gridL(iL1), 1e4*b1);
if any([iL == 1, iL == nL]) || any(W(iW, 1:nB-1) == gridW(1) | W(iW, 1:nB-1) == gridW(end))
  warning('tuneWeightsOis:edge', 'Optimum på kanten av rutnätet, utvidga rutnätet.');
end

% RMSE per band, träning och test, för några val
cand = {'bästa', gridL(iL), W(iW, :);
        'lika vikter, bästa lambda', gridL(iL1), ones(1, nB);
        'config.m', par.lambdaR, par.oisWeights};
cW = cellfun(bandW, cand(:, 3)', 'UniformOutput', false);
[eTest, infoTest] = looOisGrid(data, testDays, par, [cand{:, 2}], cW, true);
eTr = looOisGrid(data, trainDays, par, [cand{:, 2}], cW, true);
bandTest = infoTest.band;
fprintf('\n%-28s %10s %10s   RMSE per band, test [bp]\n', '', 'träning', 'test');
for c = 1:size(cand, 1)
  perBand = arrayfun(@(b) 1e4*sqrt(mean(eTest(bandTest == b, c).^2, 'omitnan')), 1:nB);
  txt = arrayfun(@(b) sprintf('%s: %.2f', bandName{b}, perBand(b)), 1:nB, 'UniformOutput', false);
  fprintf('%-28s %10.3f %10.3f   %s\n', cand{c, 1}, ...
          1e4*sqrt(mean(eTr(:, c).^2, 'omitnan')), 1e4*sqrt(mean(eTest(:, c).^2, 'omitnan')), ...
          strjoin(txt, ', '));
end

% Hur platt är kriteriet? Bästa lambda per viktprofil
[rW, iLW] = min(rmse, [], 1);
[~, ord] = sort(rW);
fprintf('\nViktprofiler sorterade efter RMSE (bästa lambda för varje):\n');
for j = ord([1:min(8, nW), max(nW-2, 1):nW])
  fprintf('  w = [%s]  lambdaR = %.1e  RMSE %.3f bp\n', num2str(W(j, :), '%6.3g'), gridL(iLW(j)), 1e4*rW(j));
end

save(fullfile(par.resultsDir, 'weightsOis.mat'), 'par', 'gridL', 'gridW', 'W', ...
     'rmse', 'trainDays', 'testDays', 'cand', 'eTest', 'bandTest');

%% Figurer
figure(1); clf;
subplot(1, 2, 1);
semilogx(gridL, 1e4*rmse(:, iW), 'o-', gridL, 1e4*rmse(:, iW1), 's-'); grid on;
legend(sprintf('w = [%s]', num2str(W(iW, :), '%.3g ')), 'w = [1 ... 1]', 'Location', 'best');
xlabel('\lambda_1'); ylabel('RMSE [bp]'); title('Leave-one-out OIS, träning');
if nB == 3
  subplot(1, 2, 2);
  R = reshape(min(rmse, [], 1), numel(gridW), numel(gridW));   % bästa lambda per profil
  imagesc(log10(gridW), log10(gridW), 1e4*R'); axis xy; colorbar;
  xlabel(['log_{10} w, ' bandName{1}]); ylabel(['log_{10} w, ' bandName{2}]);
  title(sprintf('RMSE [bp], bästa \\lambda_1 per profil, w(%s) = 1', bandName{3}));
end
exportgraphics(gcf, fullfile(par.resultsDir, 'fig_weightsOis.png'), 'Resolution', 150);

%% Hjälpfunktioner
function s = bandLabel(edges, b)
e = [0, edges, inf];
if b == 1, s = sprintf('<%g år', e(2));
elseif isinf(e(b+1)), s = sprintf('>%g år', e(b));
else, s = sprintf('%g-%g år', e(b), e(b+1)); end
end
