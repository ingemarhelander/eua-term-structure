%% tuneGR.m - Formen på vikten g_R(tau) på krökningen i steg 1, med leave-one-out på OIS
% Kan köras från vilken mapp som helst (ca 10-20 min med 14 kärnor).
% Straffet i steg 1 är lambdaR * int g_R(tau) f''(tau)^2 dtau. Här jämförs
%   konstant  g = 1 (par.gR = [])
%   LSExp     g = c^min(tau - Tb, 0): vikten växer med faktorn c per år upp
%             till brytpunkten Tb [år] och är 1 därefter. Tb = 2, c = 4 är
%             Blomvall (2017), tidigare i config.m.
% För varje form väljs lambdaR (par.gridGR) på träningsdagarna (var
% par.looStep:e), med lika OIS-vikter (par.oisWeights, valda med
% tuneWeightsOis). Kriterium: oviktad RMSE för leave-one-out-felen (ekv 20)
% i bp. Varje forms val utvärderas sedan på alla testdagar, och ett
% Diebold-Mariano-test jämför den bästa formen med konstant g och med config.m.
% För in den bästa formen i config.m (par.gR) och dess lambdaR (par.lambdaR).

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end

gridL = par.gridGR;
gridTb = [0.5 1 2 3 5];
gridC = [2 4 8 16];
form = struct('name', 'konstant', 'Tb', NaN, 'c', 1, 'g', []);
for Tb = gridTb
  for c = gridC
    form(end+1) = struct('name', sprintf('LSExp Tb=%g c=%g', Tb, c), 'Tb', Tb, 'c', c, ...
                         'g', @(tau) c.^min(tau - Tb, 0)); %#ok<SAGROW>
  end
end
nF = numel(form); nL = numel(gridL);

trainDays = find(data.dates <= par.trainEnd);
trainDays = trainDays(1:par.looStep:end)';
testDays = find(data.dates > par.trainEnd)';
edges = [0, par.oisBands, inf];
wEq = {@(o) reshape(par.oisWeights(discretize(o.T(:), edges)), [], 1)};
fprintf('%d former x %d lambdaR, %d träningsdagar, %d testdagar\n', nF, nL, numel(trainDays), numel(testDays));

%% Träning: bästa lambdaR för varje form
rmse = @(e) 1e4*sqrt(mean(e.^2, 1, 'omitnan'));
score = nan(nL, nF); nFail = zeros(1, nF);
tic;
for f = 1:nF
  p = par; p.gR = form(f).g;
  [e, ~, nFail(f)] = looOisGrid(data, trainDays, p, gridL, wEq);
  score(:, f) = rmse(e)';
  fprintf('%-22s klar (%.0f s)\n', form(f).name, toc);
end
[bestTr, iL] = min(score, [], 1);
lamF = gridL(iL);

%% Test: varje form med sitt lambdaR, alla testdagar
eTe = []; infoTe = [];
for f = 1:nF
  p = par; p.gR = form(f).g;
  [e, infoTe] = looOisGrid(data, testDays, p, lamF(f), wEq);
  eTe(:, f) = e; %#ok<SAGROW>
end
scoreTe = rmse(eTe);

%% Resultat
[~, fBest] = min(bestTr);
fConst = 1;
fCfg = find([form.Tb] == 2 & [form.c] == 4);
bandName = {'<1 år', '1-5 år', '>5 år'};
fprintf('\n%-22s %9s %9s %9s %s\n', 'form', 'lambdaR', 'träning', 'test', '  test per band [bp]');
[~, ord] = sort(bestTr);
for f = ord
  perBand = arrayfun(@(b) rmse(eTe(infoTe.band == b, f)), 1:3);
  edge = '';
  if iL(f) == 1 || iL(f) == nL, edge = '  (kant!)'; end
  fprintf('%-22s %9.2g %9.4f %9.4f   %s%s\n', form(f).name, lamF(f), bestTr(f), scoreTe(f), ...
          strjoin(arrayfun(@(b) sprintf('%s %.2f', bandName{b}, perBand(b)), 1:3, 'UniformOutput', false), ', '), edge);
end
fprintf('%d lösningar konvergerade inte (summa över former).\n', sum(nFail));

% DM-test på testdagarna (daglig MSE över OIS, Newey-West)
dm = @(a, b) dieboldMariano(dmLossDiff(dayMat(eTe(:, a), infoTe), dayMat(eTe(:, b), infoTe), ...
                                        dayMat(infoTe.T, infoTe), [0 inf]));
fprintf('\nBäst på träning: %s, lambdaR = %.2g\n', form(fBest).name, lamF(fBest));
refs = [fConst, fCfg]; labs = {'konstant g', 'LSExp Tb=2 c=4'};
for r = 1:2
  if refs(r) == fBest, continue; end
  s = dm(fBest, refs(r));
  fprintf('  mot %-16s DM = %6.2f, p = %.3f (DM < 0: bästa formen bättre på test)\n', labs{r}, s.DM, s.p);
end

save(fullfile(par.resultsDir, 'gR.mat'), 'par', 'gridL', 'gridTb', 'gridC', 'form', 'score', ...
     'bestTr', 'lamF', 'scoreTe', 'eTe', 'infoTe', 'trainDays', 'testDays', 'fBest');

%% Hjälpfunktion
function M = dayMat(x, info)
% Fel per (dag, OIS) som matris dagar x tenor, för dmLossDiff
[~, ~, d] = unique(info.day);
M = accumarray([d, info.tenor], x, [], @(v) v(1), NaN);
end
