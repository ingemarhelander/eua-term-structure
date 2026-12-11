%% tuneWeightProfiles.m - Ska korta OIS få större fel? Släta viktprofiler, flera kriterier
% Kan köras från vilken mapp som helst. Leave-one-out på OIS (ekv 20) som
% tuneWeightsOis, men med släta viktprofiler i stället för band, fler
% träningsdagar (var par.looStepP:e), tre kriterier och ett Diebold-Mariano-
% test mot lika vikter. Figurer: plotting/plotWeightProfiles.m.
%
% Profiler (E_i = lambdaR * w_i, w = 1 för långa löptider):
%   lika      w_i = 1
%   kort      w_i = min(T_i/Tc, 1)^gamma: lägre vikt (gamma > 0) eller högre
%             (gamma < 0) för löptider under Tc. Tc = 10, gamma = 2 ger
%             ungefär w ~ duration^2, dvs. fel mätt i pris i stället för ränta.
%   spread    w_i = (5 bp / median bud-sälj-spread_i)^(2*gamma), spreaden
%             per löptid över träningsperioden (data/ois_spread.mat)
% Kriterier (alla leave-one-out-fel, bp):
%   RMSE      oviktad, som tuneLambda (de största felen finns bland korta OIS)
%   lang      RMSE bara för OIS med T >= 1 år: blir resten av kurvan bättre
%             om de korta får större fel? (Ett kriterium med lika vikt per
%             band vore samma som RMSE: banden <1, 1-5, >5 år har fem inre OIS var.)
%   pris     RMSE för A_i*e_i, felet i swappens värde per nominellt belopp
%             (A = annuitet), korta OIS väger nästan inget
% Bästa (lambda, profil) väljs på träningsdagarna för varje kriterium.
% Sedan jämförs den med lika vikter på alla testdagar (DM-test, Newey-West).

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end

%% Bud-sälj-spread per löptid (läses från Excel första gången)
spreadFile = fullfile(par.root, 'data', 'ois_spread.mat');
if ~isfile(spreadFile)
  b = loadData(par.dataFile, par.oisFile, 'BID');
  a = loadData(par.dataFile, par.oisFile, 'ASK');
  assert(isequal(b.dates, data.dates), 'BID/ASK har andra datum än MID.');
  spr = a.ois.rate - b.ois.rate;                %#ok<NASGU>
  save(spreadFile, 'spr');
end
load(spreadFile, 'spr');
medSpr = median(spr(data.dates <= par.trainEnd, :), 1, 'omitnan')';
fprintf('Median bud-sälj-spread [bp]: %s\n', num2str(1e4*medSpr', '%.2g '));

%% Profiler
names = {}; wFun = {}; prm = zeros(0, 3);     % prm: [familj Tc gamma], familj 0/1/2
names{end+1} = 'lika'; wFun{end+1} = @(o) ones(numel(o.K), 1); prm(end+1, :) = [0 NaN 0];
for Tc = [0.25 0.5 1 2 3 5 10]
  for g = setdiff(-1:0.25:2, 0)
    names{end+1} = sprintf('kort Tc=%g g=%g', Tc, g); %#ok<SAGROW>
    wFun{end+1} = @(o) min(o.T(:)/Tc, 1).^g;          %#ok<SAGROW>
    prm(end+1, :) = [1 Tc g];                          %#ok<SAGROW>
  end
end
for g = [0.5 1]
  names{end+1} = sprintf('spread g=%g', g);            %#ok<SAGROW>
  wFun{end+1} = @(o) (5e-4 ./ medSpr(o.idx(:))).^(2*g); %#ok<SAGROW>
  prm(end+1, :) = [2 NaN g];                           %#ok<SAGROW>
end
gridL = par.gridPR;
nP = numel(wFun); nL = numel(gridL);

trainDays = find(data.dates <= par.trainEnd);
trainDays = trainDays(1:par.looStepP:end)';
testDays = find(data.dates > par.trainEnd)';       % alla testdagar
fprintf('%d profiler x %d lambda = %d kombinationer, %d träningsdagar, %d testdagar\n', ...
        nP, nL, nP*nL, numel(trainDays), numel(testDays));

%% Leave-one-out på träningsdagarna
tic;
[eTr, infoTr, nFail] = looOisGrid(data, trainDays, par, gridL, wFun);
fprintf('Träning klar på %.0f s (%d lösningar konvergerade inte)\n', toc, nFail);

crit = {'RMSE', 'lang', 'pris'};
nK = numel(crit);
score = zeros(nL, nP, nK);
for k = 1:nK
  score(:, :, k) = reshape(critValue(eTr, infoTr, crit{k}), nL, nP);
end

%% Bästa per kriterium och jämförelse med lika vikter
best = struct('crit', crit, 'l', [], 'p', [], 'lEq', []);
for k = 1:nK
  S = score(:, :, k);
  [~, ib] = min(S(:));
  [best(k).l, best(k).p] = ind2sub(size(S), ib);
  [~, best(k).lEq] = min(S(:, 1));                % lika vikter, bästa lambda
  edge = best(k).l == 1 || best(k).l == nL;
  fprintf('\n%s: bästa %s, lambdaR = %.2g, %.4f bp%s\n   lika vikter: lambdaR = %.2g, %.4f bp\n', ...
          crit{k}, names{best(k).p}, gridL(best(k).l), S(ib), repmat(' (KANT AV RUTNÄTET)', 1, edge), ...
          gridL(best(k).lEq), S(best(k).lEq, 1));
end

% Testperioden: varje kriteriums vinnare och lika vikter (dess bästa lambda), parvis
cL = []; cW = {}; cName = {};
for k = 1:nK
  cL(end+1) = gridL(best(k).l);   cW{end+1} = wFun{best(k).p}; cName{end+1} = names{best(k).p}; %#ok<SAGROW>
  cL(end+1) = gridL(best(k).lEq); cW{end+1} = wFun{1};         cName{end+1} = 'lika';           %#ok<SAGROW>
end
tic;
[eTe, infoTe] = looOisGrid(data, testDays, par, cL, cW, true);
[eTrC, infoTrC] = looOisGrid(data, trainDays, par, cL, cW, true);
fprintf('\nTest klart på %.0f s\n', toc);

fprintf('\n%-6s %-24s %9s | %9s %9s | DM-test mot lika vikter (test)\n', ...
        'krit.', 'vinnare', 'lambdaR', 'träning', 'test');
dm = zeros(nK, 2);
for k = 1:nK
  c = 2*k - 1; c0 = 2*k;
  vTr = critValue(eTrC(:, [c c0]), infoTrC, crit{k});
  vTe = critValue(eTe(:, [c c0]), infoTe, crit{k});
  [dm(k, 1), dm(k, 2)] = dmTest(eTe(:, c), eTe(:, c0), infoTe, crit{k});
  fprintf('%-6s %-24s %9.2g | %9.4f %9.4f | vinnaren\n', crit{k}, cName{c}, cL(c), vTr(1), vTe(1));
  fprintf('%-6s %-24s %9.2g | %9.4f %9.4f | DM = %5.2f, p = %.3f\n', '', 'lika', cL(c0), ...
          vTr(2), vTe(2), dm(k, 1), dm(k, 2));
end
fprintf('DM < 0: vinnaren bättre än lika vikter på testperioden. p < 0,05: skillnaden är signifikant.\n');

save(fullfile(par.resultsDir, 'weightProfiles.mat'), 'par', 'gridL', 'names', 'prm', ...
     'crit', 'score', 'best', 'medSpr', 'cL', 'cName', 'eTe', 'infoTe', 'dm', ...
     'trainDays', 'testDays');

%% Hjälpfunktioner
function v = critValue(e, info, crit)
% Kriteriets värde [bp] för varje kolumn i e
switch crit
  case 'RMSE'
    v = sqrt(mean(e.^2, 1, 'omitnan'));
  case 'lang'
    v = sqrt(mean(e(info.T >= 1, :).^2, 1, 'omitnan'));
  case 'pris'
    v = sqrt(mean((info.A .* e).^2, 1, 'omitnan'));
end
v = 1e4*v;
end

function [stat, p] = dmTest(e1, e2, info, crit)
% Diebold-Mariano: förlust per dag under kriteriet, d_t = L1_t - L2_t,
% Newey-West-varians (dagarna ligger i följd på testperioden)
[g, ~, dayId] = unique(info.day);
L = zeros(numel(g), 2);
for t = 1:numel(g)
  r = dayId == t;
  L(t, 1) = critValue(e1(r), info(r, :), crit)^2;
  L(t, 2) = critValue(e2(r), info(r, :), crit)^2;
end
d = L(:, 1) - L(:, 2);
d = d(~isnan(d));
N = numel(d); h = floor(4*(N/100)^(2/9));
dc = d - mean(d);
s = sum(dc.^2)/N;
for j = 1:h
  s = s + 2*(1 - j/(h + 1)) * sum(dc(1+j:end).*dc(1:end-j))/N;
end
stat = mean(d) / sqrt(s/N);
p = erfc(abs(stat)/sqrt(2));                     % tvåsidigt, normalfördelning
end
