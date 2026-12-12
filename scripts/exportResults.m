%% exportResults.m - Alla resultat som tabeller i text, underlag till rapportens resultatkapitel
% Läser resultaten från runModel, runBootstrap och runDisc (OIS-felen från
% runLooOis) och de redan gjorda valen av straffvikter (tuneWeightsOis,
% tuneGR, tuneDecember, tuneLambdaDisc). Ingen ny skattning och inget nytt
% val av lambda eller vikter görs: straffvikterna är de i config/config.m.
% Skriver
%   results/rapport/resultat.md   alla tabeller i en fil (markdown) med
%                                 rubriker, förklaringar och nyckeltal överst
%   results/rapport/csv/*.csv     varje tabell för sig, oavrundad
% Tar några minuter (selectDay för alla dagar, kurvorna på ett rutnät).
% Kan köras från vilken mapp som helst.
%
% Avsnitt i resultat.md:
%   1  Körning: inställningar, kontroll att resultatfilerna har config.m:s straffvikter
%   2  Data: dagar, instrument, spotpris och OIS per år
%   3  Val av straffvikter (redan gjorda, ur tune*-filerna) och hur valet håller på testperioden
%   4  Anpassning i skattningen: fel i OIS, futures och spotpris, olösta dagar
%   5  Leave-one-out futures: alla metoder totalt, per löptid, december/övriga, år, förfallomånad
%   6  Leave-one-out OIS per löptid (kräver runLooOis)
%   7  Diebold-Mariano: alla par av metoder, futures och OIS, euromått och robusthet
%   8  Terminsstrukturerna: ränta och convenience yield per år, andel negativ, samband
%   9  Kurvornas form och stabilitet över tid
%  10  Exempeldagarna: kurvorna på ett löptidsrutnät, marknad mot modell
%  11  Felen och marknaden: volatilitet och dagar med störst fel

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end
tStart = tic;

outDir = fullfile(par.resultsDir, 'rapport');
csvDir = fullfile(outDir, 'csv');
if ~isfolder(csvDir), mkdir(csvDir); end
if ~isempty(dir(fullfile(csvDir, '*.csv')))
  delete(fullfile(csvDir, '*.csv'));                  % tabeller från en tidigare körning
end
md = {};                                              % rader i resultat.md efter nyckeltalen
key = {};                                             % nyckeltal, överst i resultat.md
bp = 1e4;                                             % decimalform -> baspunkter
tick = 0.01;                                          % €/t per prissteg (ICE)

%% Metoder och resultat
mth = struct( ...
  'name',  {'spline', 'bootstrap', 'diskretiserad'}, ...
  'short', {'spline', 'boot', 'disc'}, ...
  'file',  {'results.mat', 'results_boot.mat', 'results_disc.mat'}, ...
  'fEval', {@(c, t) splineEval(c.sp, c.xi, t), @bootEval, @discEval}, ...
  'iEval', {@(c, t) splineIntegral(c.sp, t) * c.xi, @bootIntegral, @discIntegral}, ...
  'tEnd',  {@(c) max(c.sp.knots), @(c) max(c.knots), @(c) numel(c.f) * c.dt});
nM = numel(mth);
short = {mth.short};
dates = data.dates; K = numel(dates);
nF = numel(data.fut.ric); nO = numel(data.ois.tenor);
res = cell(nM, 1);
for m = 1:nM
  f = fullfile(par.resultsDir, mth(m).file);
  if ~isfile(f)
    error('exportResults:file', '%s saknas. Kör runModel, runBootstrap och runDisc först.', f);
  end
  vars = intersect({'par', 'curveR', 'curveQ', 'err', 'errOis', 'zS'}, who('-file', f));
  res{m} = load(f, vars{:});
  if ~isfield(res{m}, 'zS'), res{m}.zS = zeros(K, 1); end           % bootstrap: exakt
  if ~isfield(res{m}, 'errOis') || isempty(res{m}.errOis), res{m}.errOis = nan(K, nO); end
  d = dir(f); mth(m).fileDate = datetime(d.datenum, 'ConvertFrom', 'datenum');
end

% Gemensamma storheter
test = dates > par.trainEnd; train = ~test; allDays = true(K, 1);
yr = year(dates); years = unique(yr)';
T = days(data.fut.expiry - dates) / 365;              % K x nF löptid [år]
isDec = month(data.fut.expiry) == 12;                 % 1 x nF decemberkontrakt
expMonth = month(data.fut.expiry);                    % 1 x nF förfallomånad
Tois = cellfun(@tenorYears, data.ois.tenor);          % 1 x nO nominell löptid [år]
tenorLbl = erase(data.ois.tenor, {'EUREST', '='});
[~, oisOrd] = sort(Tois);
Fbar = data.fut.price;
logRet = [NaN; diff(log(data.spot))];
vol20 = sqrt(252) * movstd(logRet, [19 0], 'omitnan', 'Endpoints', 'fill');   % som analyzeErrors
edges = par.dmBands; nB = numel(edges) - 1;
bandLbl = compose('%g-%g år', edges(1:end-1)', edges(2:end)');
perName = {'test', 'träning', 'hela'}; perMask = {test, train, allDays};
monthNames = {'jan', 'feb', 'mar', 'apr', 'maj', 'jun', 'jul', 'aug', 'sep', 'okt', 'nov', 'dec'};
masksY = [arrayfun(@(y) yr == y, years, 'UniformOutput', false), {train, test, allDays}];
labelsY = [string(years), "träning", "test", "hela"];

%% Instrumenten per dag (selectDay), parallellt om en pool redan är igång
fprintf('selectDay för %d dagar...\n', K);
pool = gcp('nocreate'); nW = 0;
if ~isempty(pool), nW = pool.NumWorkers; end
dayInfo = cell(K, 1);
parfor (k = 1:K, nW)
  dayInfo{k} = selectDay(data, k, par);
end
nFutDay = cellfun(@(d) numel(d.fut.T), dayInfo);
nOisDay = cellfun(@(d) numel(d.ois.K), dayInfo);
obs = false(K, nF);                                   % observationer efter rensning
for k = 1:K, obs(k, dayInfo{k}.fut.idx) = true; end

%% Fel i skattningen (in-sample) för alla metoder
fprintf('Fel i skattningen...\n');
errInFut = cell(nM, 1); errInOis = cell(nM, 1); solved = false(K, nM);
for m = 1:nM
  eF = nan(K, nF); eO = nan(K, nO);
  for k = 1:K
    d = dayInfo{k}; cR = res{m}.curveR{k}; cQ = res{m}.curveQ{k};
    if isempty(cR) || isempty(cQ), continue; end
    solved(k, m) = cR.solved;
    R = mth(m).iEval(cR, d.fut.T); Q = mth(m).iEval(cQ, d.fut.T);
    eF(k, d.fut.idx) = log(d.fut.F) - (log(d.S) + res{m}.zS(k) + R - Q);   % ln F̄ - ln F*
    for i = 1:numel(d.ois.K)
      eO(k, d.ois.idx(i)) = d.ois.K(i) - swapRate(mth(m).iEval, cR, d.ois.sched(i));
    end
  end
  errInFut{m} = eF; errInOis{m} = eO;
end

% Gemensam mask för leave-one-out (som runDM): alla metoder har ett fel och
% steg 1 löstes för alla metoder den dagen
curvesR = cellfun(@(r) r.curveR, res, 'UniformOutput', false);
[okFut, solvedAll] = dmMask(cellfun(@(r) r.err, res, 'UniformOutput', false), curvesR);
errF = cell(nM, 1); eurF = cell(nM, 1);
for m = 1:nM
  errF{m} = res{m}.err; errF{m}(~okFut) = NaN;
  eurF{m} = Fbar .* (1 - exp(-errF{m}));             % F̄ - F* i €/t
end
hasOis = cellfun(@(r) any(~isnan(r.errOis(:))), res)';
errO = cell(nM, 1);
if any(hasOis)
  okOis = dmMask(cellfun(@(r) r.errOis, res(hasOis), 'UniformOutput', false), curvesR);
  for m = 1:nM, errO{m} = res{m}.errOis; errO{m}(~okOis) = NaN; end
end

%% 1. Körning och inställningar
fprintf('1. Körning\n');
md{end+1} = '## 1 Körning och inställningar';
md{end+1} = '';
spTest = splineMatrices([0; 1; 2; 3]);
endCond = endCondition(spTest);
lam = @(x) sprintf('%.4g (10^%.2f)', x, log10(x));
setting = {
  'trainEnd',    char(string(par.trainEnd, 'yyyy-MM-dd')), 'sista dag i träningsperioden, test därefter'
  'minT',        sprintf('%.4g år', par.minT),             'futures med kortare löptid utesluts'
  'lambdaR',     lam(par.lambdaR),     'lambda_1, splinen steg 1 (OIS)'
  'oisWeights',  mat2str(par.oisWeights), sprintf('vikt per OIS-band, gränser %s år', mat2str(par.oisBands))
  'gR',          fstr(par.gR),         'vikt på f_r''''^2 i steg 1 (LSExp, Blomvall 2017)'
  'lambdaQ',     lam(par.lambdaQ),     'lambda_2, splinen steg 2 (futures)'
  'lambdaS',     lam(par.lambdaS),     'vikt på spotfelet z_S'
  'futWeights',  fstr(par.futWeights), 'vikt på futuresfelen i steg 2, normeras per dag'
  'gQ',          fstr(par.gQ),         'vikt på f_q''''^2 i steg 2'
  'lambdaRDisc', lam(par.lambdaRDisc), 'lambda_1, diskretiserad'
  'lambdaQDisc', lam(par.lambdaQDisc), 'lambda_2, diskretiserad'
  'lambdaSDisc', lam(par.lambdaSDisc), 'spotvikt, diskretiserad'
  'randvillkor', endCond,              'splinen (splineMatrices i nuvarande kod)'
  'dmBands',     mat2str(par.dmBands), 'löptidsband [år] i utvärderingen'};
tab = cell2table(setting, 'VariableNames', {'parameter', 'varde', 'beskrivning'});
md = addTable(md, csvDir, 'T1_1_installningar', 'Inställningar (config.m)', ...
  'Straffvikterna är redan valda med tune-skripten (avsnitt 3) och skattas inte om här.', tab);

% Kontroll: har resultatfilerna samma straffvikter och randvillkor som config.m?
lamFields = {{'lambdaR', 'lambdaQ', 'lambdaS'}, {}, {'lambdaRDisc', 'lambdaQDisc', 'lambdaSDisc'}};
rows = cell(nM, 8);
for m = 1:nM
  p = res{m}.par; fl = lamFields{m};
  if isempty(fl)
    lamTxt = "inga (exakt)"; same = "–";
  else
    v = cellfun(@(x) getf(p, x), fl);
    lamTxt = string(strjoin(arrayfun(@(x) sprintf('%.4g', x), v, 'UniformOutput', false), ' / '));
    ok = isequal(v, cellfun(@(x) par.(x), fl));
    if m == 1
      ok = ok && strcmp(fstr(getf(p, 'futWeights')), fstr(par.futWeights)) ...
              && strcmp(fstr(getf(p, 'gR')), fstr(par.gR));
    end
    if ok, same = "ja"; else, same = "NEJ, kör om"; end
  end
  if m == 1
    cond = string(endCondition(res{1}.curveR{find(~cellfun(@isempty, res{1}.curveR), 1)}.sp));
    if cond ~= string(endCond), cond = cond + " (NEJ, kör om runModel)"; end
  else
    cond = "–";
  end
  rows(m, :) = {string(mth(m).name), mth(m).fileDate, lamTxt, same, cond, ...
                nnz(~solved(:, m)), nnz(~isnan(res{m}.err)), nnz(~isnan(res{m}.errOis))};
end
tab = cell2table(rows, 'VariableNames', {'metod', 'filens_datum', 'lambda_R_Q_S_i_filen', ...
  'samma_som_config', 'randvillkor_i_filen', 'olosta_dagar_steg1', 'loo_futures_obs', 'loo_OIS_obs'});
md = addTable(md, csvDir, 'T1_2_kontroll', 'Kontroll av resultatfilerna', ...
  'loo_OIS_obs = 0 betyder att OIS-felen saknas: kör runLooOis (bootstrap räknar dem i runBootstrap).', tab);

%% 2. Data
fprintf('2. Data\n');
md{end+1} = '## 2 Data';
md{end+1} = '';
order = [3 2 1];                                      % hela, träning, test
rows = cell(3, 14);
for i = 1:3
  msk = perMask{order(i)};
  rows(i, :) = {string(perName{order(i)}), dates(find(msk, 1)), dates(find(msk, 1, 'last')), nnz(msk), ...
    sum(nFutDay(msk)), nnz(any(obs(msk, :), 1)), mean(nFutDay(msk)), min(nFutDay(msk)), max(nFutDay(msk)), ...
    sum(nOisDay(msk)), mean(nOisDay(msk)), min(nOisDay(msk)), max(nOisDay(msk)), nnz(okFut(msk, :))};
end
tab = cell2table(rows, 'VariableNames', {'period', 'forsta_dag', 'sista_dag', 'dagar', ...
  'futures_obs', 'kontrakt', 'futures_per_dag', 'futures_min', 'futures_max', ...
  'OIS_obs', 'OIS_per_dag', 'OIS_min', 'OIS_max', 'loo_futures_obs_gemensam'});
nShort = nnz(~isnan(Fbar) & Fbar > 0 & T >= 0 & T < par.minT);
md = addTable(md, csvDir, 'T2_1_oversikt', 'Översikt över datan', sprintf(['Efter rensning (selectDay). ' ...
  '%d futuresnoteringar med löptid under %.3g år uteslöts. loo_futures_obs_gemensam: observationer ' ...
  'med leave-one-out-fel för alla tre metoderna (första och sista kontraktet lämnas aldrig ut).'], nShort, par.minT), tab);

oisShow = {'1M', '1Y', '2Y', '5Y', '10Y'};
iShow = cellfun(@(s) find(strcmp(tenorLbl, s), 1), oisShow);
nY = numel(years);
V = nan(nY, 15);
for y = 1:nY
  msk = yr == years(y); s = data.spot(msk);
  V(y, :) = [nnz(msk), mean(s), min(s), max(s), s(end), 100*sqrt(252)*std(logRet(msk), 'omitnan'), ...
    100*mean(data.ois.rate(msk, iShow), 1, 'omitnan'), mean(nFutDay(msk)), min(nFutDay(msk)), ...
    max(nFutDay(msk)), mean(nOisDay(msk))];
end
decShare = arrayfun(@(y) nnz(obs(yr == y, isDec)) / nnz(obs(yr == y, :)), years)';
tab = [table(years', 'VariableNames', {'ar'}), array2table(V, 'VariableNames', {'dagar', 'spot_medel', ...
  'spot_min', 'spot_max', 'spot_sista', 'spot_vol_pct', 'OIS_1M_pct', 'OIS_1Y_pct', 'OIS_2Y_pct', ...
  'OIS_5Y_pct', 'OIS_10Y_pct', 'futures_per_dag', 'futures_min', 'futures_max', 'OIS_per_dag'}), ...
  table(decShare, 'VariableNames', {'andel_dec_obs'})];
md = addTable(md, csvDir, 'T2_2_per_ar', 'Marknaden per år', ...
  'Spotpris i €/t, volatilitet = annualiserad standardavvikelse för dagliga log-avkastningar, OIS = medel av €STR-OIS (mid) i %.', tab);

rows = cell(nB + 1, 7);
for b = 1:nB + 1
  if b <= nB, in = T >= edges(b) & T < edges(b+1); lbl = bandLbl{b}; else, in = T >= 0; lbl = 'alla'; end
  rows(b, :) = {string(lbl), nnz(obs & in & train), nnz(obs & in & test), nnz(obs & in & train & isDec), ...
    nnz(obs & in & test & isDec), nnz(okFut & in & train), nnz(okFut & in & test)};
end
tab = cell2table(rows, 'VariableNames', {'band', 'obs_traning', 'obs_test', 'dec_traning', 'dec_test', ...
  'loo_traning', 'loo_test'});
md = addTable(md, csvDir, 'T2_3_obs_per_lopptid', 'Futuresobservationer per löptidsband', ...
  'obs = efter rensning, dec = decemberkontrakt, loo = med leave-one-out-fel för alla metoder.', tab);

rows = {};
for mo = 1:12
  cols = expMonth == mo;
  if ~any(obs(:, cols), 'all'), continue; end
  rows(end+1, :) = {string(monthNames{mo}), nnz(any(obs(:, cols), 1)), nnz(obs(:, cols)), ...
    nnz(obs(train, cols)), nnz(obs(test, cols)), nnz(obs(:, cols)) / nnz(obs)}; %#ok<SAGROW>
end
tab = cell2table(rows, 'VariableNames', {'forfallomanad', 'kontrakt', 'obs', 'obs_traning', 'obs_test', 'andel_obs'});
md = addTable(md, csvDir, 'T2_4_per_forfallomanad', 'Kontrakt och observationer per förfallomånad', '', tab);
key{end+1} = sprintf(['Data: %s – %s, %d handelsdagar (träning %d t.o.m. %s, test %d), %d futuresobservationer ' ...
  'efter rensning, i snitt %.1f futures och %.1f OIS per dag.'], string(dates(1), 'yyyy-MM-dd'), ...
  string(dates(end), 'yyyy-MM-dd'), K, nnz(train), string(par.trainEnd, 'yyyy-MM-dd'), nnz(test), ...
  nnz(obs), mean(nFutDay), mean(nOisDay));

%% 3. Val av straffvikter (redan gjorda, ur tune*-filerna)
fprintf('3. Straffvikter\n');
md{end+1} = '## 3 Val av straffvikter (redan gjorda)';
md{end+1} = '';
md{end+1} = ['Tabellerna läses ur resultatfilerna från tune-skripten. Inget val görs om här. ' ...
  'Valen gjordes före randvillkoret f''(sista knuten) = 0 om filerna är äldre än den ändringen.'];
md{end+1} = '';

f = fullfile(par.resultsDir, 'weightsOis.mat');
if isfile(f)
  W = load(f);
  iW1 = find(all(W.W == 1, 2), 1);
  rBest = min(W.rmse, [], 2);
  tab = table(W.gridL(:), log10(W.gridL(:)), bp*W.rmse(:, iW1), bp*rBest, ...
    'VariableNames', {'lambdaR', 'log10_lambdaR', 'RMSE_lika_vikter_bp', 'RMSE_basta_bandvikter_bp'});
  md = addTable(md, csvDir, 'T3_1_lambdaR_spline', 'Steg 1, splinen: λ1 mot leave-one-out-fel för OIS (träning)', ...
    sprintf(['tuneWeightsOis, %d träningsdagar (var %d:e), g_R = %s. Valt i config.m: λ1 = %.4g med lika vikter. ' ...
    'RMSE_basta_bandvikter: bästa bandvikter för varje λ1.'], numel(W.trainDays), W.par.looStep, ...
    fstr(W.par.gR), par.lambdaR), tab);
  nBo = numel(W.par.oisBands) + 1;
  bNames = oisBandNames(W.par.oisBands);
  rows = cell(size(W.cand, 1), 4 + nBo);
  for c = 1:size(W.cand, 1)
    perBand = arrayfun(@(b) bp*rmsn(W.eTest(W.bandTest == b, c)), 1:nBo);
    rows(c, :) = [{string(W.cand{c, 1}), W.cand{c, 2}, string(mat2str(W.cand{c, 3}, 3)), bp*rmsn(W.eTest(:, c))}, ...
                  num2cell(perBand)];
  end
  tab = cell2table(rows, 'VariableNames', [{'kandidat', 'lambdaR', 'bandvikter', 'RMSE_test_bp'}, ...
    strcat('RMSE_test_', bNames, '_bp')]);
  md = addTable(md, csvDir, 'T3_2_bandvikter_test', 'Steg 1, splinen: bandvikter på testperioden', ...
    sprintf('tuneWeightsOis, %d testdagar (var %d:e).', numel(W.testDays), W.par.looStep), tab);
end

f = fullfile(par.resultsDir, 'gR.mat');
if isfile(f)
  G = load(f);
  fCfg = find([G.form.Tb] == 2 & [G.form.c] == 4, 1);
  nFo = numel(G.form);
  Td = dayMat(G.infoTe.T, G.infoTe, nO);
  dmV = nan(nFo, 1); pV = nan(nFo, 1);
  for fo = 1:nFo
    if fo == fCfg, continue; end
    s = dieboldMariano(dmLossDiff(dayMat(G.eTe(:, fo), G.infoTe, nO), dayMat(G.eTe(:, fCfg), G.infoTe, nO), Td, [0 inf]));
    dmV(fo) = s.DM; pV(fo) = s.p;
  end
  perBand = nan(nFo, 3);
  for fo = 1:nFo
    perBand(fo, :) = arrayfun(@(b) bp*rmsn(G.eTe(G.infoTe.band == b, fo)), 1:3);
  end
  tab = table(string({G.form.name})', [G.form.Tb]', [G.form.c]', G.lamF(:), log10(G.lamF(:)), G.bestTr(:), ...
    G.scoreTe(:), perBand(:, 1), perBand(:, 2), perBand(:, 3), dmV, pV, (1:nFo)' == fCfg, ...
    'VariableNames', {'form', 'Tb', 'c', 'lambdaR', 'log10_lambdaR', 'RMSE_traning_bp', 'RMSE_test_bp', ...
    'RMSE_test_under1_bp', 'RMSE_test_1_5_bp', 'RMSE_test_over5_bp', 'DM_mot_config', 'p', 'i_config'});
  tab = sortrows(tab, 'RMSE_traning_bp');
  md = addTable(md, csvDir, 'T3_3_form_gR', 'Steg 1, splinen: formen på krökningsvikten g_R (tuneGR)', ...
    sprintf(['g = c^min(τ - Tb, 0). λ1 valt per form på %d träningsdagar, utvärderat på %d testdagar. ' ...
    'DM < 0: formen bättre än config.m-formen (LSExp Tb = 2, c = 4) på test.'], numel(G.trainDays), numel(G.testDays)), tab);
  tab = table(G.gridL(:), log10(G.gridL(:)), G.score(:, fCfg), 'VariableNames', {'lambdaR', 'log10_lambdaR', 'RMSE_traning_bp'});
  md = addTable(md, csvDir, 'T3_4_lambdaR_LSExp', 'Steg 1, splinen: λ1-kurvan för LSExp Tb = 2, c = 4 (tuneGR, träning)', '', tab);
end

f = fullfile(par.resultsDir, 'december.mat');
if isfile(f)
  E = load(f, 'gridQ', 'gridS', 'gridW', 'gridB', 'scoreV', 'bestV', 'lamQ', 'lamS', 'scoreE', 'dmE', 'pvE', ...
           'lamE', 'iCfW', 'iCfB', 'iEqW', 'iEqB', 'valDays', 'evalDays');
  [iw, ib] = ndgrid(1:numel(E.gridW), 1:numel(E.gridB));
  tab = table(E.gridB(ib(:))', E.gridW(iw(:))', E.lamQ(:), E.lamS(:), E.bestV(:), E.scoreE(:), E.dmE(:), ...
    E.pvE(:), iw(:) == E.iCfW & ib(:) == E.iCfB, iw(:) == E.iEqW & ib(:) == E.iEqB, ...
    'VariableNames', {'b', 'wND', 'lambdaQ', 'lambdaS', 'RMSE_val_bp', 'RMSE_test_bp', 'DM_mot_lika', 'p', ...
    'i_config', 'lika_vikter'});
  tab = sortrows(tab, 'RMSE_val_bp');
  md = addTable(md, csvDir, 'T3_5_futuresvikter', 'Steg 2, splinen: vikter på futuresfelen (tuneDecember)', ...
    sprintf(['w_j = T_j^b (1 för december, annars wND). λ2 och λS valda per profil på valperioden ' ...
    '(%d träningsdagar), utvärderade på %d testdagar. RMSE i ln F. DM < 0: bättre än lika vikter på test.'], ...
    numel(E.valDays), numel(E.evalDays)), tab);
  iS = find(E.gridS == E.lamS(E.iCfW, E.iCfB), 1);
  sV = squeeze(E.scoreV(:, :, E.iCfW, E.iCfB));
  [~, iqT] = min(E.lamE(:, iS));
  tab = table(E.gridQ(:), log10(E.gridQ(:)), sV(:, iS), E.lamE(:, iS), ...
    'VariableNames', {'lambdaQ', 'log10_lambdaQ', 'RMSE_val_bp', 'RMSE_test_bp'});
  md = addTable(md, csvDir, 'T3_6_lambdaQ_spline', 'Steg 2, splinen: λ2-kurvan för vald viktprofil', ...
    sprintf(['λS = %.3g. Valt λ2 = %.4g (valperioden); på testperioden hade λ2 = %.4g gett lägst RMSE ' ...
    '(%.3f bp mot %.3f bp för valt λ2).'], E.gridS(iS), par.lambdaQ, E.gridQ(iqT), E.lamE(iqT, iS), ...
    E.lamE(E.gridQ == E.lamQ(E.iCfW, E.iCfB), iS)), tab);
  tab = table(E.gridS(:), min(sV, [], 1)', min(E.lamE, [], 1)', 'VariableNames', ...
    {'lambdaS', 'RMSE_val_bp_basta_lambdaQ', 'RMSE_test_bp_basta_lambdaQ'});
  md = addTable(md, csvDir, 'T3_7_lambdaS_spline', 'Steg 2, splinen: spotvikten λS (bästa λ2 för varje λS)', '', tab);
end

f = fullfile(par.resultsDir, 'lambda_disc.mat');
if isfile(f)
  L = load(f);
  tab = table(L.par.gridR(:), log10(L.par.gridR(:)), bp*L.rmseR(:), 'VariableNames', {'lambdaR', 'log10_lambdaR', 'RMSE_traning_bp'});
  md = addTable(md, csvDir, 'T3_8_lambdaR_disc', 'Steg 1, diskretiserad: λ1 mot leave-one-out-fel för OIS (tuneLambdaDisc)', ...
    sprintf('%d träningsdagar. Valt λ1 = %.4g (config.m: %.4g).', numel(L.days), L.lambdaR, par.lambdaRDisc), tab);
  iS = find(L.par.gridS == L.lambdaS, 1);
  tab = table(L.par.gridQ(:), log10(L.par.gridQ(:)), bp*L.rmseQ(:, iS), 'VariableNames', {'lambdaQ', 'log10_lambdaQ', 'RMSE_traning_bp'});
  md = addTable(md, csvDir, 'T3_9_lambdaQ_disc', 'Steg 2, diskretiserad: λ2 mot leave-one-out-fel i ln F (tuneLambdaDisc)', ...
    sprintf('λS = %.3g. Valt λ2 = %.4g (config.m: %.4g, λS = %.3g, platt för λS ≥ 1e5).', L.lambdaS, L.lambdaQ, ...
    par.lambdaQDisc, par.lambdaSDisc), tab);
end

%% 4. Anpassning i skattningen
fprintf('4. Anpassning i skattningen\n');
md{end+1} = '## 4 Anpassning i skattningen (in-sample)';
md{end+1} = '';
rows = {};
for m = 1:nM
  for i = [2 1]
    msk = perMask{i};
    eO = errInOis{m}(msk, :); eFi = errInFut{m}(msk, :); z = res{m}.zS(msk);
    rIn = rmsn(eFi); rLoo = rmsn(res{m}.err(msk, :));
    ratio = rLoo / rIn; if bp*rIn < 1e-6, ratio = NaN; end
    rows(end+1, :) = {string(mth(m).name), string(perName{i}), bp*rmsn(eO), bp*maxabs(eO), bp*rIn, bp*maxabs(eFi), ...
      bp*mean(z), bp*std(z), bp*mean(abs(z)), bp*max(abs(z)), nnz(~solved(msk, m)), bp*rLoo, ratio}; %#ok<SAGROW>
  end
end
tab = cell2table(rows, 'VariableNames', {'metod', 'period', 'OIS_RMSE_bp', 'OIS_max_bp', 'futures_RMSE_bp', ...
  'futures_max_bp', 'zS_medel_bp', 'zS_std_bp', 'zS_medelabs_bp', 'zS_max_bp', 'olosta_dagar', ...
  'futures_loo_RMSE_bp', 'kvot_loo_in'});
md = addTable(md, csvDir, 'T4_1_in_sample', 'Fel i skattningen (alla instrument med)', ...
  ['OIS: noterad ränta minus modellens swapränta (ekv 15). Futures: ln F̄ - ln F* med F* = S·exp(z_S + R - Q). ' ...
  'Bootstrap går exakt genom priserna. kvot_loo_in = leave-one-out-RMSE (egen mask) / RMSE i skattningen.'], tab);

tab = table(string(tenorLbl(oisOrd))', Tois(oisOrd)', 'VariableNames', {'lopptid', 'T_ar'});
for m = 1:nM
  tab.(['RMSE_test_bp_' short{m}]) = arrayfun(@(j) bp*rmsn(errInOis{m}(test, j)), oisOrd)';
end
for m = 1:nM
  tab.(['medel_test_bp_' short{m}]) = arrayfun(@(j) bp*mean(errInOis{m}(test, j), 'omitnan'), oisOrd)';
end
md = addTable(md, csvDir, 'T4_2_in_sample_OIS', 'OIS-fel i skattningen per löptid, testperioden', ...
  'Hur nära kurvan går de noterade OIS-räntorna när alla OIS är med (λ1 avgör).', tab);

%% 5. Leave-one-out futures
fprintf('5. Leave-one-out futures\n');
md{end+1} = '## 5 Leave-one-out-fel för futures (ekv 23)';
md{end+1} = '';
md{end+1} = ['Fel = ln F̄ - ln F*_{-j}: kontrakt j utesluts, kurvan skattas på övriga och kontraktet prissätts. ' ...
  'Positivt fel: modellpriset för lågt. Alla metoder på samma observationer (gemensam mask som runDM).'];
md{end+1} = '';
rows = {};
for i = 1:3
  for m = 1:nM
    e = errF{m}(perMask{i}, :); u = eurF{m}(perMask{i}, :);
    e = e(~isnan(e)); u = u(~isnan(u));
    rows(end+1, :) = [{string(perName{i}), string(mth(m).name)}, num2cell(errStats(e)), ...
      {rmsn(u), mean(abs(u)), rmsn(u)/tick, mean(abs(e) < 10/bp), mean(abs(e) < 25/bp)}]; %#ok<SAGROW>
  end
end
tabLoo = cell2table(rows, 'VariableNames', {'period', 'metod', 'n', 'medelfel_bp', 'RMSE_bp', 'MAE_bp', ...
  'median_abs_bp', 'P95_abs_bp', 'max_abs_bp', 'RMSE_eur_t', 'MAE_eur_t', 'RMSE_prissteg', ...
  'andel_under_10bp', 'andel_under_25bp'});
md = addTable(md, csvDir, 'T5_1_loo_totalt', 'Leave-one-out futures, totalt', ...
  '€/t: F̄ - F* = F̄(1 - exp(-fel)). Ett prissteg = 0,01 €/t.', tabLoo);
for m = 1:nM
  r = tabLoo(tabLoo.period == "test" & tabLoo.metod == mth(m).name, :);
  key{end+1} = sprintf('Leave-one-out futures, test, %s: RMSE %.2f bp av ln F (%.3f €/t, %.1f prissteg), medelfel %.2f bp, n = %d.', ...
    mth(m).name, r.RMSE_bp, r.RMSE_eur_t, r.RMSE_prissteg, r.medelfel_bp, r.n); %#ok<SAGROW>
end

tabs = {};
for i = [1 2]
  masks = arrayfun(@(b) perMask{i} & T >= edges(b) & T < edges(b+1), 1:nB, 'UniformOutput', false);
  tb = wide(bandLbl, 'band', masks, errF, eurF, short);
  tabs{end+1} = [table(repmat(string(perName{i}), height(tb), 1), 'VariableNames', {'period'}), tb]; %#ok<SAGROW>
end
md = addTable(md, csvDir, 'T5_2_loo_per_lopptid', 'Leave-one-out futures per löptidsband', ...
  'RMSE och medelfel i bp av ln F, RMSE_eur i €/t.', vertcat(tabs{:}));

tabs = {};
for i = 1:3
  tb = wide({'december', 'övriga'}, 'kontrakt', {perMask{i} & isDec, perMask{i} & ~isDec}, errF, eurF, short);
  tabs{end+1} = [table(repmat(string(perName{i}), height(tb), 1), 'VariableNames', {'period'}), tb]; %#ok<SAGROW>
end
md = addTable(md, csvDir, 'T5_3_loo_dec', 'Leave-one-out futures, decemberkontrakt mot övriga', '', vertcat(tabs{:}));

tb = wide(cellstr(string(years)), 'ar', arrayfun(@(y) yr == y, years, 'UniformOutput', false), errF, eurF, short);
md = addTable(md, csvDir, 'T5_4_loo_per_ar', 'Leave-one-out futures per år', '', tb);

tabs = {};
for i = [1 2]
  mo = unique(expMonth);
  tb = wide(monthNames(mo), 'forfallomanad', arrayfun(@(x) perMask{i} & expMonth == x, mo, 'UniformOutput', false), ...
            errF, eurF, short);
  tabs{end+1} = [table(repmat(string(perName{i}), height(tb), 1), 'VariableNames', {'period'}), tb]; %#ok<SAGROW>
end
md = addTable(md, csvDir, 'T5_5_loo_per_manad', 'Leave-one-out futures per förfallomånad', '', vertcat(tabs{:}));

pairs = {[1 2], [1 3], [3 2]};
pairName = cellfun(@(p) sprintf('%s mot %s', mth(p(1)).name, mth(p(2)).name), pairs, 'UniformOutput', false);
dayMse = cellfun(@(e) mean(e.^2, 2, 'omitnan'), errF, 'UniformOutput', false);   % K x 1
rows = {};
for i = 1:3
  for p = 1:numel(pairs)
    a = errF{pairs{p}(1)}(perMask{i}, :); b = errF{pairs{p}(2)}(perMask{i}, :);
    v = ~isnan(a) & ~isnan(b);
    dA = dayMse{pairs{p}(1)}(perMask{i}); dB = dayMse{pairs{p}(2)}(perMask{i});
    dv = ~isnan(dA) & ~isnan(dB);
    rows(end+1, :) = {string(perName{i}), string(pairName{p}), nnz(v), mean(abs(a(v)) < abs(b(v))), ...
      nnz(dv), mean(dA(dv) < dB(dv))}; %#ok<SAGROW>
  end
  D = [dayMse{:}]; D = D(perMask{i}, :); D = D(all(~isnan(D), 2), :);
  [~, best] = min(D, [], 2);
  rows(end+1, :) = {string(perName{i}), "spline bäst av tre", NaN, NaN, size(D, 1), mean(best == 1)}; %#ok<SAGROW>
end
tab = cell2table(rows, 'VariableNames', {'period', 'jamforelse', 'obs', 'andel_obs_A_battre', 'dagar', 'andel_dagar_A_battre'});
md = addTable(md, csvDir, 'T5_6_loo_parvis', 'Hur ofta är den första metoden bättre?', ...
  'andel_obs_A_battre: andel observationer med |fel_A| < |fel_B|. andel_dagar_A_battre: andel dagar med lägre medelkvadratfel.', tab);

dailyR = cellfun(@(x) bp*sqrt(x), dayMse, 'UniformOutput', false);
rows = {};
for i = 1:3
  for m = 1:nM
    x = dailyR{m}(perMask{i}); x = x(~isnan(x));
    rows(end+1, :) = {string(perName{i}), string(mth(m).name), numel(x), mean(x), quant(x, 0.5), quant(x, 0.9), max(x)}; %#ok<SAGROW>
  end
end
tab = cell2table(rows, 'VariableNames', {'period', 'metod', 'dagar', 'medel_bp', 'median_bp', 'P90_bp', 'max_bp'});
md = addTable(md, csvDir, 'T5_7_loo_daglig_RMSE', 'Fördelning av daglig leave-one-out-RMSE', '', tab);

rows = {};
for m = 1:nM
  e = res{m}.err;
  rows(end+1, :) = {string(mth(m).name), nnz(~isnan(e(train, :))), bp*rmsn(e(train, :)), ...
    nnz(~isnan(e(test, :))), bp*rmsn(e(test, :))}; %#ok<SAGROW>
end
tab = cell2table(rows, 'VariableNames', {'metod', 'obs_traning', 'RMSE_traning_bp', 'obs_test', 'RMSE_test_bp'});
md = addTable(md, csvDir, 'T5_8_loo_egen_mask', 'Leave-one-out futures med varje metods egen mask', ...
  sprintf('Som kontroll av den gemensamma masken (%d av %d dagar har steg 1 löst för alla metoder).', ...
  nnz(solvedAll), K), tab);

%% 6. Leave-one-out OIS
fprintf('6. Leave-one-out OIS\n');
md{end+1} = '## 6 Leave-one-out-fel för OIS (ekv 20)';
md{end+1} = '';
if ~any(hasOis)
  md{end+1} = 'OIS-felen saknas för alla metoder. Kör runLooOis (och runBootstrap).';
  md{end+1} = '';
else
  mO = find(hasOis);
  if ~all(hasOis)
    md{end+1} = sprintf('OIS-felen saknas för: %s. Kör runLooOis.', strjoin({mth(~hasOis).name}, ', '));
    md{end+1} = '';
  end
  md{end+1} = ['Fel = noterad OIS-ränta minus swapräntan från kurvan skattad utan den OIS:en, i bp. ' ...
    'Första och sista OIS lämnas aldrig ut. Gemensam mask för metoderna med OIS-fel.'];
  md{end+1} = '';
  rows = {};
  for i = 1:3
    for m = mO
      rows(end+1, :) = [{string(perName{i}), string(mth(m).name)}, num2cell(errStats(errO{m}(perMask{i}, :)))]; %#ok<SAGROW>
    end
  end
  tabOis = cell2table(rows, 'VariableNames', {'period', 'metod', 'n', 'medelfel_bp', 'RMSE_bp', 'MAE_bp', ...
    'median_abs_bp', 'P95_abs_bp', 'max_abs_bp'});
  md = addTable(md, csvDir, 'T6_1_loo_OIS_totalt', 'Leave-one-out OIS, totalt', '', tabOis);
  for m = mO
    r = tabOis(tabOis.period == "test" & tabOis.metod == mth(m).name, :);
    key{end+1} = sprintf('Leave-one-out OIS, test, %s: RMSE %.3f bp, medelfel %.3f bp, n = %d.', ...
      mth(m).name, r.RMSE_bp, r.medelfel_bp, r.n); %#ok<SAGROW>
  end
  tabs = {};
  for i = [1 2]
    masks = arrayfun(@(j) perMask{i} & (1:nO) == j, oisOrd, 'UniformOutput', false);
    tb = wide(tenorLbl(oisOrd), 'lopptid', masks, errO(mO), {}, short(mO));
    tabs{end+1} = [table(repmat(string(perName{i}), height(tb), 1), 'VariableNames', {'period'}), tb]; %#ok<SAGROW>
  end
  md = addTable(md, csvDir, 'T6_2_loo_OIS_per_lopptid', 'Leave-one-out OIS per löptid', 'RMSE och medelfel i bp.', vertcat(tabs{:}));
  tb = wide(cellstr(string(years)), 'ar', arrayfun(@(y) yr == y, years, 'UniformOutput', false), errO(mO), {}, short(mO));
  md = addTable(md, csvDir, 'T6_3_loo_OIS_per_ar', 'Leave-one-out OIS per år', '', tb);
end

%% 7. Diebold-Mariano
fprintf('7. Diebold-Mariano\n');
md{end+1} = '## 7 Diebold-Mariano-test (ekv 24-25)';
md{end+1} = '';
md{end+1} = ['d_t = dagligt medel av fel_A² - fel_B² över kontrakten i bandet, Newey-West-varians. ' ...
  'DM < 0 och alpha nära 1: metod A (den första) har lägre kvadratiskt fel. p är tvåsidigt. ' ...
  'imp_eur_t = sqrt(2/π)·sqrt(|d̄|) i €/t med tecknet från d̄ (negativt = A bättre), ' ...
  'med 95 %-intervall (Söderbäck, Blomvall & Singull 2022). dBar i bp² av ln F.'];
md{end+1} = '';
tabs = {};
for p = 1:numel(pairs)
  A = pairs{p}(1); B = pairs{p}(2);
  for i = [1 2]
    msk = perMask{i};
    tb = dmTab(errF{A}(msk, :), errF{B}(msk, :), T(msk, :), edges, bandLbl, eurF{A}(msk, :), eurF{B}(msk, :));
    tabs{end+1} = [table(repmat(string(pairName{p}), height(tb), 1), repmat(string(perName{i}), height(tb), 1), ...
      'VariableNames', {'jamforelse', 'period'}), tb]; %#ok<SAGROW>
  end
end
tabDM = vertcat(tabs{:});
md = addTable(md, csvDir, 'T7_1_DM_futures', 'Diebold-Mariano, futures, per löptidsband', '', tabDM);
for p = 1:2
  r = tabDM(tabDM.jamforelse == pairName{p} & tabDM.period == "test" & tabDM.band == "alla", :);
  key{end+1} = sprintf(['DM futures, test, %s: DM = %.2f, alpha = %.4f, p = %.3g, RMSE %.2f mot %.2f bp, ' ...
    'förbättring %.4f €/t (95 %%: %.4f till %.4f), %.1f prissteg.'], pairName{p}, r.DM, r.alpha, r.p, ...
    r.RMSE_A_bp, r.RMSE_B_bp, r.imp_eur_t, r.imp_lo_eur_t, r.imp_hi_eur_t, r.imp_prissteg); %#ok<SAGROW>
end

% Robusthet: antal lags i Newey-West och per år (raden "alla")
Lset = {[], 5, 10, 20, 40};
rows = {};
for p = 1:numel(pairs)
  d = dmLossDiff(errF{pairs{p}(1)}(test, :), errF{pairs{p}(2)}(test, :), T(test, :), [0 inf]);
  v = {string(pairName{p})};
  for l = 1:numel(Lset)
    s = dieboldMariano(d, Lset{l});
    if l == 1, v = [v, {s.lag}]; end %#ok<AGROW>
    v = [v, {s.DM, s.alpha}]; %#ok<AGROW>
  end
  rows(end+1, :) = v; %#ok<SAGROW>
end
tab = cell2table(rows, 'VariableNames', {'jamforelse', 'L_regel', 'DM_regel', 'alpha_regel', 'DM_L5', 'alpha_L5', ...
  'DM_L10', 'alpha_L10', 'DM_L20', 'alpha_L20', 'DM_L40', 'alpha_L40'});
md = addTable(md, csvDir, 'T7_2_DM_lags', 'Diebold-Mariano, futures, test: känslighet för antal lags', ...
  'L_regel = floor(4(N/100)^(2/9)).', tab);

rows = {};
for p = 1:numel(pairs)
  for y = years
    msk = yr == y;
    a = errF{pairs{p}(1)}(msk, :); b = errF{pairs{p}(2)}(msk, :);
    s = dieboldMariano(dmLossDiff(a, b, T(msk, :), [0 inf]));
    rows(end+1, :) = {string(pairName{p}), y, s.n, bp*rmsn(a), bp*rmsn(b), s.DM, s.alpha, s.p}; %#ok<SAGROW>
  end
end
tab = cell2table(rows, 'VariableNames', {'jamforelse', 'ar', 'dagar', 'RMSE_A_bp', 'RMSE_B_bp', 'DM', 'alpha', 'p'});
md = addTable(md, csvDir, 'T7_3_DM_per_ar', 'Diebold-Mariano, futures, per år (alla löptider)', ...
  'Träningsåren som kontroll: λ valdes där.', tab);

if nnz(hasOis) >= 2
  tabs = {};
  for p = 1:numel(pairs)
    A = pairs{p}(1); B = pairs{p}(2);
    if ~hasOis(A) || ~hasOis(B), continue; end
    for i = [1 2]
      msk = perMask{i};
      tb = dmTab(errO{A}(msk, :), errO{B}(msk, :), Tois, edges, bandLbl);
      tabs{end+1} = [table(repmat(string(pairName{p}), height(tb), 1), repmat(string(perName{i}), height(tb), 1), ...
        'VariableNames', {'jamforelse', 'period'}), tb]; %#ok<SAGROW>
    end
  end
  tabDMo = vertcat(tabs{:});
  md = addTable(md, csvDir, 'T7_4_DM_OIS', 'Diebold-Mariano, OIS, per löptidsband', ...
    'Band efter OIS-kontraktets nominella löptid. dBar i bp² av räntan.', tabDMo);
  for p = 1:2
    r = tabDMo(tabDMo.jamforelse == pairName{p} & tabDMo.period == "test" & tabDMo.band == "alla", :);
    if isempty(r), continue; end
    key{end+1} = sprintf('DM OIS, test, %s: DM = %.2f, alpha = %.4f, p = %.3g, RMSE %.3f mot %.3f bp.', ...
      pairName{p}, r.DM, r.alpha, r.p, r.RMSE_A_bp, r.RMSE_B_bp); %#ok<SAGROW>
  end
end

%% 8. Terminsstrukturerna
fprintf('8. Terminsstrukturerna\n');
tauR = [0.25 0.5 1 2 3 5 7 10]; tauQ = [0.25 0.5 1 2 3 4 5];
nR = numel(tauR); nQ = numel(tauQ);
nameR = arrayfun(@tauName, tauR, 'UniformOutput', false);
nameQ = arrayfun(@tauName, tauQ, 'UniformOutput', false);
Gc = struct('FR', {}, 'YR', {}, 'FQ', {}, 'YQ', {}, 'shR', {}, 'shQ', {});
for m = 1:nM
  FR = nan(K, nR); YR = FR; FQ = nan(K, nQ); YQ = FQ; shR = nan(K, 6); shQ = shR;
  for k = 1:K
    cR = res{m}.curveR{k}; cQ = res{m}.curveQ{k};
    if ~isempty(cR)
      e = mth(m).tEnd(cR); in = tauR <= e + 1e-9;
      FR(k, in) = mth(m).fEval(cR, tauR(in)')';
      YR(k, in) = mth(m).iEval(cR, tauR(in)')' ./ tauR(in);
      shR(k, :) = shape(mth(m).fEval, cR, e);
    end
    if ~isempty(cQ)
      e = mth(m).tEnd(cQ); in = tauQ <= e + 1e-9;
      FQ(k, in) = mth(m).fEval(cQ, tauQ(in)')';
      YQ(k, in) = mth(m).iEval(cQ, tauQ(in)')' ./ tauQ(in);
      shQ(k, :) = shape(mth(m).fEval, cQ, e);
    end
  end
  Gc(m) = struct('FR', FR, 'YR', YR, 'FQ', FQ, 'YQ', YQ, 'shR', shR, 'shQ', shQ);
end

% Marknadens implicita yield (ekv 18) med R bootstrappad ur OIS (exakt), som fig12
qMkt = nan(K, nF);
for k = 1:K
  d = dayInfo{k};
  R = bootIntegral(res{2}.curveR{k}, d.fut.T);
  qMkt(k, d.fut.idx) = R ./ d.fut.T - log(d.fut.F / d.S) ./ d.fut.T;
end

md{end+1} = '## 8 Terminsstrukturerna';
md{end+1} = '';
md{end+1} = ['r(τ) = R(τ)/τ nollkupongränta, f_r(τ) terminsränta, q̄(τ) = Q(τ)/τ genomsnittlig convenience yield ' ...
  'fram till τ, f_q(τ) momentan convenience yield. Alla i % om inget annat anges, medel över dagarna. ' ...
  'Kurvorna utvärderas bara inom sina knutar (ingen extrapolering).'];
md{end+1} = '';
pct = @(x) 100*mean(x, 1, 'omitnan');
sdv = @(x) 100*std(x, 0, 1, 'omitnan');
neg = @(x) sum(x < 0, 1) ./ sum(~isnan(x), 1);
md = addTable(md, csvDir, 'T8_1_r_spline', 'Splinen: nollkupongränta r(τ) [%]', '', ...
  meanTab(Gc(1).YR, masksY, labelsY, strcat('r_', nameR), pct));
md = addTable(md, csvDir, 'T8_2_fr_spline', 'Splinen: terminsränta f_r(τ) [%]', '', ...
  meanTab(Gc(1).FR, masksY, labelsY, strcat('fr_', nameR), pct));
tabQ = meanTab(Gc(1).YQ, masksY, labelsY, strcat('qbar_', nameQ), pct);
md = addTable(md, csvDir, 'T8_3_qbar_spline', 'Splinen: genomsnittlig convenience yield q̄(τ) = Q(τ)/τ [%]', '', tabQ);
md = addTable(md, csvDir, 'T8_4_qbar_std_spline', 'Splinen: standardavvikelse för q̄(τ) över dagarna [procentenheter]', '', ...
  meanTab(Gc(1).YQ, masksY, labelsY, strcat('qbar_', nameQ), sdv));
md = addTable(md, csvDir, 'T8_5_fq_spline', 'Splinen: momentan convenience yield f_q(τ) [%]', '', ...
  meanTab(Gc(1).FQ, masksY, labelsY, strcat('fq_', nameQ), pct));

tabN = meanTab(Gc(1).YQ, masksY, labelsY, strcat('andel_neg_', nameQ), neg);
allNegMkt = nan(K, 1);
for k = 1:K
  q = qMkt(k, ~isnan(qMkt(k, :)));
  if ~isempty(q), allNegMkt(k) = all(q < 0); end
end
tabN.andel_fq_neg_hela_kurvan = cellfun(@(x) mean(Gc(1).shQ(x, 6) < 0, 'omitnan'), masksY)';
tabN.andel_fq_pos_hela_kurvan = cellfun(@(x) mean(Gc(1).shQ(x, 5) > 0, 'omitnan'), masksY)';
tabN.andel_alla_qbar_marknad_neg = cellfun(@(x) mean(allNegMkt(x), 'omitnan'), masksY)';
md = addTable(md, csvDir, 'T8_6_andel_negativ', 'Andel dagar med negativ convenience yield', ...
  ['andel_neg_τ: andel dagar med q̄(τ) < 0 (splinen). fq_neg/pos_hela_kurvan: f_q < 0 resp. > 0 på hela kurvan. ' ...
  'alla_qbar_marknad_neg: alla kontraktens implicita yield (ekv 18, R bootstrappad ur OIS) negativa.'], tabN);
for i = [2 1]
  r = tabQ(tabQ.period == string(perName{i}), :); rn = tabN(tabN.period == string(perName{i}), :);
  key{end+1} = sprintf(['Convenience yield (spline), %s: q̄(1 år) = %.3f %%, q̄(3 år) = %.3f %%; ' ...
    'q̄(1 år) < 0 %.0f %% av dagarna, f_q < 0 på hela kurvan %.0f %% av dagarna.'], perName{i}, ...
    r.qbar_1Y, r.qbar_3Y, 100*rn.andel_neg_1Y, 100*rn.andel_fq_neg_hela_kurvan); %#ok<SAGROW>
end

tabs = {}; tabsR = {};
for m = 1:nM
  tb = meanTab(Gc(m).YQ, perMask, perName, strcat('qbar_', nameQ), pct);
  tabs{end+1} = [table(repmat(string(mth(m).name), height(tb), 1), 'VariableNames', {'metod'}), tb]; %#ok<SAGROW>
  tb = meanTab(Gc(m).YR, perMask, perName, strcat('r_', nameR), pct);
  tabsR{end+1} = [table(repmat(string(mth(m).name), height(tb), 1), 'VariableNames', {'metod'}), tb]; %#ok<SAGROW>
end
md = addTable(md, csvDir, 'T8_7_qbar_metoder', 'q̄(τ) per metod [%]', '', vertcat(tabs{:}));
md = addTable(md, csvDir, 'T8_8_r_metoder', 'r(τ) per metod [%]', '', vertcat(tabsR{:}));

tauC = [1 2 3 5];
[~, iRc] = ismember(tauC, tauR); [~, iQc] = ismember(tauC, tauQ);
carry = Gc(1).YR(:, iRc) - Gc(1).YQ(:, iQc);
tb = meanTab(Gc(1).YR(:, iRc), masksY, labelsY, strcat('r_', nameR(iRc)), pct);
tb2 = meanTab(carry, masksY, labelsY, strcat('r_minus_qbar_', nameR(iRc)), pct);
tb = [tb, tb2(:, 2:end)];                            % utan den andra periodkolumnen
md = addTable(md, csvDir, 'T8_9_carry', 'Splinen: ränta och terminspåslag per år (R - Q)/τ [%]', ...
  '(R - Q)/τ = r - q̄ är futurespriset över spotpriset per år enligt modellen (ekv 6, utan z_S). Över r betyder negativ q̄.', tb);

rows = {};
for i = [2 1]
  for b = 1:nB
    x = qMkt(perMask{i} & T >= edges(b) & T < edges(b+1)); x = x(~isnan(x));
    if isempty(x), continue; end
    rows(end+1, :) = {string(perName{i}), string(bandLbl{b}), numel(x), 100*mean(x), 100*quant(x, 0.5), ...
      100*std(x), mean(x < 0)}; %#ok<SAGROW>
  end
end
tab = cell2table(rows, 'VariableNames', {'period', 'band', 'n', 'medel_pct', 'median_pct', 'std_pct', 'andel_neg'});
md = addTable(md, csvDir, 'T8_10_qbar_marknad', 'Marknadens implicita convenience yield (ekv 18) per löptidsband', ...
  'q̄_j = R(T_j)/T_j - ln(F̄_j/S)/T_j med R bootstrappad ur OIS, oberoende av convenience yield-kurvan.', tab);

iq = @(t) find(tauQ == t); ir = @(t) find(tauR == t);
S8 = struct('qbar_1Y', Gc(1).YQ(:, iq(1)), 'qbar_3Y', Gc(1).YQ(:, iq(3)), 'r_1Y', Gc(1).YR(:, ir(1)), ...
  'r_3Y', Gc(1).YR(:, ir(3)), 'ln_S', log(data.spot), 'vol20', vol20, ...
  'lutning_qbar_3Y_6M', Gc(1).YQ(:, iq(3)) - Gc(1).YQ(:, iq(0.5)), 'lutning_r_5Y_1Y', Gc(1).YR(:, ir(5)) - Gc(1).YR(:, ir(1)));
cp = {'qbar_1Y', 'r_1Y'; 'qbar_1Y', 'ln_S'; 'qbar_1Y', 'vol20'; 'qbar_1Y', 'lutning_r_5Y_1Y'; 'qbar_3Y', 'r_3Y'; ...
      'qbar_3Y', 'ln_S'; 'lutning_qbar_3Y_6M', 'ln_S'; 'lutning_qbar_3Y_6M', 'r_1Y'; 'qbar_1Y', 'qbar_3Y'};
rows = cell(size(cp, 1), 8);
for c = 1:size(cp, 1)
  x = S8.(cp{c, 1}); y = S8.(cp{c, 2});
  dx = [NaN; diff(x)]; dy = [NaN; diff(y)];
  rows(c, :) = [{string(cp{c, 1}), string(cp{c, 2})}, cellfun(@(msk) pc(x(msk), y(msk)), perMask([3 2 1]), 'UniformOutput', false), ...
    cellfun(@(msk) pc(dx(msk), dy(msk)), perMask([3 2 1]), 'UniformOutput', false)];
end
tab = cell2table(rows, 'VariableNames', {'x', 'y', 'korr_niva_hela', 'korr_niva_traning', 'korr_niva_test', ...
  'korr_andring_hela', 'korr_andring_traning', 'korr_andring_test'});
md = addTable(md, csvDir, 'T8_11_korrelationer', 'Splinen: korrelationer för convenience yield', ...
  'Pearson, nivåer och dagliga ändringar. vol20 = annualiserad 20-dagars volatilitet i ln S.', tab);

rows = {};
for m = 1:nM
  for t = [1 2 3]
    for i = [3 1]
      dq = diff(Gc(m).YQ(:, iq(t))); dr = diff(Gc(m).YR(:, ir(t)));
      msk = perMask{i}(2:end) & perMask{i}(1:end-1);
      ok = msk & ~isnan(dq) & ~isnan(dr);
      X = [ones(nnz(ok), 1), dr(ok)]; beta = X \ dq(ok);
      r2 = 1 - sum((dq(ok) - X*beta).^2) / sum((dq(ok) - mean(dq(ok))).^2);
      rows(end+1, :) = {string(mth(m).name), string(tauName(t)), string(perName{i}), nnz(ok), beta(2), r2}; %#ok<SAGROW>
    end
  end
end
tab = cell2table(rows, 'VariableNames', {'metod', 'tau', 'period', 'dagar', 'beta', 'R2'});
md = addTable(md, csvDir, 'T8_12_dq_mot_dr', 'Hur mycket av en ändring i räntan tas upp av convenience yield?', ...
  'OLS Δq̄(τ) = a + β·Δr(τ) på dagliga ändringar. β nära 1: ett fel eller en ändring i R tas upp av Q (rapport 4.5).', tab);

%% 9. Kurvornas form och stabilitet
fprintf('9. Form och stabilitet\n');
md{end+1} = '## 9 Kurvornas form och stabilitet';
md{end+1} = '';
rows = {};
for m = 1:nM
  for c = 1:2
    if c == 1, sh = Gc(m).shR; cn = "f_r"; else, sh = Gc(m).shQ; cn = "f_q"; end
    for i = [1 2]
      x = sh(perMask{i}, :); x = x(~isnan(x(:, 1)), :);
      rows(end+1, :) = {string(mth(m).name), cn, string(perName{i}), size(x, 1), mean(x(:, 1)), ...
        quant(x(:, 2), 0.5), mean(x(:, 2)), mean(x(:, 3)), mean(x(:, 4)), mean(x(:, 5)), mean(x(:, 6))}; %#ok<SAGROW>
    end
  end
end
tab = cell2table(rows, 'VariableNames', {'metod', 'kurva', 'period', 'dagar', 'totalvariation_bp', ...
  'krokning_median', 'krokning_medel', 'extrempunkter', 'spann_bp', 'min_bp', 'max_bp'});
md = addTable(md, csvDir, 'T9_1_form', 'Kurvornas form (medel över dagarna)', ...
  ['totalvariation = Σ|Δf| på dagligt rutnät [bp]. krökning = Σ(Δ²f/h²)²·h på månadsrutnät, h = 1/12 år, f i bp. ' ...
  'extrempunkter = teckenbyten i Δf på månadsrutnätet. Hela kurvan fram till sista knuten.'], tab);

rows = {};
for m = 1:nM
  for i = [1 2]
    v = {string(mth(m).name), string(perName{i})};
    for X = {Gc(m).FR, Gc(m).YR, Gc(m).FQ, Gc(m).YQ}
      [a, b] = dayChange(X{1}, perMask{i});
      v = [v, {a, b}]; %#ok<AGROW>
    end
    rows(end+1, :) = v; %#ok<SAGROW>
  end
end
tab = cell2table(rows, 'VariableNames', {'metod', 'period', 'fr_medelabs_bp', 'fr_rms_bp', 'r_medelabs_bp', 'r_rms_bp', ...
  'fq_medelabs_bp', 'fq_rms_bp', 'qbar_medelabs_bp', 'qbar_rms_bp'});
md = addTable(md, csvDir, 'T9_2_stabilitet', 'Ändring dag för dag på löptidsrutnätet', ...
  sprintf('Medel av |x_t - x_{t-1}| och RMS över dagar och löptiderna τ = %s år (ränta) och %s år (convenience yield), i bp.', ...
  mat2str(tauR), mat2str(tauQ)), tab);

tabs = {};
for m = 1:nM
  v = arrayfun(@(j) dayChange(Gc(m).YQ(:, j), test), 1:nQ);
  w = arrayfun(@(j) dayChange(Gc(m).FQ(:, j), test), 1:nQ);
  tabs{end+1} = [table(string(mth(m).name), 'VariableNames', {'metod'}), ...
    array2table([v, w], 'VariableNames', [strcat('qbar_', nameQ), strcat('fq_', nameQ)])]; %#ok<SAGROW>
end
md = addTable(md, csvDir, 'T9_3_stabilitet_per_tau', 'Medel |ändring dag för dag| per löptid, convenience yield, test [bp]', '', vertcat(tabs{:}));

%% 10. Exempeldagarna
fprintf('10. Exempeldagarna\n');
md{end+1} = '## 10 Exempeldagarna (samma som i figurerna)';
md{end+1} = '';
pickDates = datetime({'2021-06-01', '2022-10-03', '2024-06-03', '2026-12-01'});
for n = 1:numel(pickDates)
  k = find(dates >= pickDates(n), 1);
  if isempty(k), continue; end
  d = dayInfo{k}; ds = char(string(dates(k), 'yyyy-MM-dd')); tag = strrep(ds, '-', '');
  md{end+1} = sprintf('### Exempeldag %s', ds); %#ok<SAGROW>
  md{end+1} = sprintf('Spot %.2f €/t, %d futures, %d OIS, z_S: %s.', d.S, numel(d.fut.T), numel(d.ois.K), ...
    strjoin(arrayfun(@(m) sprintf('%s %.2f bp', mth(m).name, bp*res{m}.zS(k)), 1:nM, 'UniformOutput', false), ', ')); %#ok<SAGROW>
  md{end+1} = ''; %#ok<SAGROW>
  tb = table(tauR', 'VariableNames', {'tau'});
  for m = 1:nM, tb.(['fr_' short{m}]) = 100*Gc(m).FR(k, :)'; end
  for m = 1:nM, tb.(['r_' short{m}]) = 100*Gc(m).YR(k, :)'; end
  md = addTable(md, csvDir, ['T10_' tag '_ranta'], sprintf('%s: räntekurvan [%%]', ds), '', tb);
  tb = table(tauQ', 'VariableNames', {'tau'});
  for m = 1:nM, tb.(['fq_' short{m}]) = 100*Gc(m).FQ(k, :)'; end
  for m = 1:nM, tb.(['qbar_' short{m}]) = 100*Gc(m).YQ(k, :)'; end
  md = addTable(md, csvDir, ['T10_' tag '_convyield'], sprintf('%s: convenience yield [%%]', ds), '', tb);
  idx = d.ois.idx;
  tb = table(string(tenorLbl(idx))', d.ois.T, 100*d.ois.K, 'VariableNames', {'lopptid', 'T_ar', 'K_pct'});
  for m = 1:nM, tb.(['fel_skattning_bp_' short{m}]) = bp*errInOis{m}(k, idx)'; end
  for m = 1:nM, tb.(['loo_bp_' short{m}]) = bp*res{m}.errOis(k, idx)'; end
  md = addTable(md, csvDir, ['T10_' tag '_OIS'], sprintf('%s: OIS, noterad ränta och fel', ds), '', tb);
  idx = d.fut.idx;
  tb = table(string(data.fut.ric(idx))', d.fut.T, d.fut.isDec(:), d.fut.F, 100*qMkt(k, idx)', ...
    'VariableNames', {'kontrakt', 'T_ar', 'dec', 'F', 'qbar_marknad_pct'});
  for m = 1:nM, tb.(['F_modell_' short{m}]) = d.fut.F .* exp(-errInFut{m}(k, idx)'); end
  for m = 1:nM, tb.(['loo_bp_' short{m}]) = bp*res{m}.err(k, idx)'; end
  md = addTable(md, csvDir, ['T10_' tag '_futures'], sprintf('%s: futures, marknad mot modell', ds), ...
    'F_modell: modellpris när alla kontrakt är med. loo: leave-one-out-fel i bp av ln F.', tb);
end

%% 11. Felen och marknaden
fprintf('11. Felen och marknaden\n');
md{end+1} = '## 11 Felen och marknadsläget';
md{end+1} = '';
absZ = abs(res{1}.zS);
vars = {'vol20', vol20; 'ln_S', log(data.spot); 'futures_per_dag', nFutDay; 'abs_zS_spline', absZ};
rows = {};
for m = 1:nM
  for v = 1:size(vars, 1)
    rows(end+1, :) = [{string(mth(m).name), string(vars{v, 1})}, ...
      cellfun(@(msk) pc(dailyR{m}(msk), vars{v, 2}(msk)), perMask([3 2 1]), 'UniformOutput', false)]; %#ok<SAGROW>
  end
end
tab = cell2table(rows, 'VariableNames', {'metod', 'variabel', 'korr_hela', 'korr_traning', 'korr_test'});
md = addTable(md, csvDir, 'T11_1_fel_korrelationer', 'Korrelation mellan daglig leave-one-out-RMSE och marknadsläget', '', tab);

[~, ord] = sort(dailyR{1}, 'descend', 'MissingPlacement', 'last');
nTop = 15; rows = cell(nTop, 11);
for i = 1:nTop
  k = ord(i);
  [~, j] = max(abs(errF{1}(k, :)));
  per = "träning"; if test(k), per = "test"; end
  rows(i, :) = {dates(k), per, nnz(~isnan(errF{1}(k, :))), dailyR{1}(k), dailyR{2}(k), dailyR{3}(k), ...
    100*vol20(k), data.spot(k), string(data.fut.ric{j}), T(k, j), bp*errF{1}(k, j)};
end
tab = cell2table(rows, 'VariableNames', {'datum', 'period', 'obs', 'RMSE_spline_bp', 'RMSE_boot_bp', 'RMSE_disc_bp', ...
  'vol20_pct', 'spot', 'storsta_fel_kontrakt', 'T_ar', 'storsta_fel_spline_bp'});
md = addTable(md, csvDir, 'T11_2_samsta_dagar', 'De 15 dagarna med störst daglig leave-one-out-RMSE (splinen)', '', tab);

V = nan(nY, nM + 2);
for y = 1:nY
  msk = yr == years(y);
  V(y, :) = [cellfun(@(x) mean(x(msk), 'omitnan'), dailyR)', 100*mean(vol20(msk), 'omitnan'), NaN];
  V(y, end) = V(y, 1) / V(y, nM + 1);
end
tab = [table(years', 'VariableNames', {'ar'}), array2table(V, 'VariableNames', ...
  [strcat('daglig_RMSE_bp_', short), {'vol20_pct', 'kvot_spline_vol'}])];
md = addTable(md, csvDir, 'T11_3_fel_och_vol_per_ar', 'Daglig leave-one-out-RMSE och volatilitet per år', '', tab);

%% Skriv resultat.md
gitHash = gitLine(root, 'rev-parse --short HEAD');
gitBranch = gitLine(root, 'rev-parse --abbrev-ref HEAD');
file = fullfile(outDir, 'resultat.md');
fid = fopen(file, 'w', 'n', 'UTF-8');
fprintf(fid, '# Resultat: terminsstrukturen för EUA (spline, bootstrap, diskretiserad)\n\n');
fprintf(fid, 'Skapad %s med scripts/exportResults.m, git %s (%s), MATLAB %s.\n\n', ...
  string(datetime('now'), 'yyyy-MM-dd HH:mm'), gitHash, gitBranch, version);
fprintf(fid, ['Konventioner: bp = 0,01 %%. Fel = marknad - modell. Futuresfel i ln F (bp), OIS-fel i ränta (bp). ' ...
  'Träning t.o.m. %s, test därefter. Varje tabell finns som csv (oavrundad) i csv/.\n\n'], string(par.trainEnd, 'yyyy-MM-dd'));
fprintf(fid, '## Nyckeltal\n\n');
fprintf(fid, '- %s\n', key{:});
fprintf(fid, '\n');
fprintf(fid, '%s\n', md{:});
fclose(fid);
fprintf('\nSparat: %s (%d tabeller i %s), %.0f s\n', file, numel(dir(fullfile(csvDir, '*.csv'))), csvDir, toc(tStart));

%% Hjälpfunktioner
function md = addTable(md, csvDir, name, ttl, note, tab)
% Lägger till en tabell i resultat.md (rubrik, förklaring, markdown) och sparar den som csv
writetable(tab, fullfile(csvDir, [name '.csv']), 'Encoding', 'UTF-8');
md{end+1} = sprintf('### %s', ttl);
md{end+1} = strtrim(sprintf('`csv/%s.csv`. %s', name, note));
md{end+1} = '';
md = [md, mdTable(tab)];
md{end+1} = '';
end

function lines = mdTable(tab)
% Tabell som markdown, tal formaterade med fmtNum
v = tab.Properties.VariableNames;
nR = height(tab); nC = numel(v);
C = strings(nR, nC);
for j = 1:nC
  col = tab.(v{j});
  for i = 1:nR
    C(i, j) = fmtCell(col(i, :), v{j});
  end
end
lines = cell(1, nR + 2);
lines{1} = ['| ' strjoin(v, ' | ') ' |'];
lines{2} = ['|' repmat(' --- |', 1, nC)];
for i = 1:nR, lines{i+2} = char("| " + strjoin(C(i, :), " | ") + " |"); end
end

function s = fmtCell(x, name)
if iscell(x), x = x{1}; end
if isstring(x) || ischar(x)
  s = string(x); if ismissing(s), s = "–"; end
elseif isdatetime(x)
  if isnat(x), s = "–"; else, s = string(x, 'yyyy-MM-dd'); end
elseif islogical(x)
  if x, s = "ja"; else, s = "nej"; end
elseif isnumeric(x)
  s = fmtNum(double(x), name);
else
  s = string(x);
end
end

function s = fmtNum(x, name)
% alpha med 4 decimaler, p med 3 värdesiffror, heltal som heltal, annars 4 värdesiffror
ln = lower(name);
if isnan(x), s = "–";
elseif isinf(x), s = string(sprintf('%g', x));
elseif startsWith(ln, 'alpha'), s = string(sprintf('%.4f', x));
elseif strcmp(ln, 'p') || startsWith(ln, 'p_'), s = string(sprintf('%.3g', x));
elseif abs(x - round(x)) < 1e-9 && abs(x) < 1e12, s = string(sprintf('%d', round(x)));
else, s = string(sprintf('%.4g', x));
end
end

function y = tenorYears(ric)
% Nominell löptid [år] ur en OIS-RIC, t.ex. 'EUREST18M=' -> 1.5 (som runDM)
tok = regexp(ric, '(\d+)([WMY])', 'tokens', 'once');
n = str2double(tok{1});
switch tok{2}
  case 'W', y = n*7/365;
  case 'M', y = n/12;
  case 'Y', y = n;
end
end

function s = tauName(t)
% 0.25 -> '3M', 2 -> '2Y' (giltiga kolumnnamn)
if t < 1, s = sprintf('%dM', round(12*t)); else, s = sprintf('%gY', t); end
end

function names = oisBandNames(bands)
% Kolumnnamn för OIS-banden, t.ex. [1 5] -> {'under1', '1_5', 'over5'}
e = [0, bands, inf]; names = cell(1, numel(e) - 1);
for b = 1:numel(names)
  if b == 1, names{b} = sprintf('under%g', e(2));
  elseif isinf(e(b+1)), names{b} = sprintf('over%g', e(b));
  else, names{b} = sprintf('%g_%g', e(b), e(b+1)); end
end
end

function K = swapRate(iEval, c, s)
% Kurvans swapränta för ett OIS-schema (ekv 15)
D = exp(-iEval(c, [s.t0; s.tPay]));
K = (D(1) - D(end)) / sum(s.delta .* D(2:end));
end

function s = errStats(e)
% [n, medelfel, RMSE, MAE, median |e|, P95 |e|, max |e|], e i decimalform, svar i bp
e = e(~isnan(e));
if isempty(e), s = [0, nan(1, 6)]; return; end
s = [numel(e), 1e4*[mean(e), sqrt(mean(e.^2)), mean(abs(e)), quant(abs(e), 0.5), quant(abs(e), 0.95), max(abs(e))]];
end

function q = quant(x, p)
% Kvantil med linjär interpolation (utan Statistics Toolbox)
x = sort(x(~isnan(x))); n = numel(x);
if n == 0, q = NaN; return; end
pos = 1 + p*(n - 1); lo = floor(pos); hi = ceil(pos);
q = x(lo) + (pos - lo)*(x(hi) - x(lo));
end

function r = rmsn(x)
x = x(~isnan(x));
r = sqrt(mean(x.^2));
end

function r = maxabs(x)
x = x(~isnan(x));
if isempty(x), r = NaN; else, r = max(abs(x)); end
end

function s = gitLine(root, cmd)
% Sista raden av ett git-kommando (cmd.exe skriver en varning före svaret
% när MATLAB står i en UNC-mapp), 'okänd' om git saknas
[st, out] = system(sprintf('git -C "%s" %s', root, cmd));
lines = strsplit(strtrim(out), newline);
s = strtrim(lines{end});
if st ~= 0 || isempty(s), s = 'okänd'; end
end

function v = getf(s, f)
% Fält ur en struct, NaN (eller []) om det saknas
if isfield(s, f), v = s.(f); else, v = NaN; end
end

function s = fstr(f)
% Funktionshandtag som text, [] som konstant
if isempty(f), s = '[] (konstant)';
elseif isa(f, 'function_handle'), s = func2str(f);
else, s = mat2str(f); end
end

function s = endCondition(sp)
% Randvillkor i en spline från splineMatrices: fler rader i Aeq än kontinuiteten
extra = size(sp.Aeq, 1) - 3*(sp.n - 1);
if extra == 0, s = 'fria ändar';
elseif extra == 1, s = 'f''(sista knuten) = 0';
else, s = sprintf('%d extra villkor', extra); end
end

function tab = wide(label, labelName, masks, errC, eurC, short)
% En rad per mask: n, RMSE och medelfel [bp] per metod, RMSE i €/t per metod (om eurC)
nR = numel(masks); nM = numel(errC);
n = zeros(nR, 1); R = nan(nR, nM); B = R; U = R;
for r = 1:nR
  msk = masks{r} & true(size(errC{1}));
  n(r) = nnz(msk & ~isnan(errC{1}));
  for m = 1:nM
    e = errC{m}(msk); e = e(~isnan(e));
    R(r, m) = 1e4*sqrt(mean(e.^2)); B(r, m) = 1e4*mean(e);
    if ~isempty(eurC), u = eurC{m}(msk); u = u(~isnan(u)); U(r, m) = sqrt(mean(u.^2)); end
  end
end
tab = table(string(label(:)), n, 'VariableNames', {labelName, 'n'});
for m = 1:nM, tab.(['RMSE_bp_' short{m}]) = R(:, m); end
for m = 1:nM, tab.(['medel_bp_' short{m}]) = B(:, m); end
if ~isempty(eurC)
  for m = 1:nM, tab.(['RMSE_eur_' short{m}]) = U(:, m); end
end
tab = tab(n > 0, :);
end

function tab = dmTab(errA, errB, T, edges, labels, eurA, eurB)
% Diebold-Mariano per löptidsband och "alla", som dmTable i runDM
d = [dmLossDiff(errA, errB, T, edges), dmLossDiff(errA, errB, T, [0 inf])];
nB = size(d, 2);
band = [string(labels(:)); "alla"];
V = nan(nB, 9);
hasEur = nargin > 5;
if hasEur
  dE = [dmLossDiff(eurA, eurB, T, edges), dmLossDiff(eurA, eurB, T, [0 inf])];
  W = nan(nB, 5);
end
for b = 1:nB
  if b < nB, in = (T >= edges(b) & T < edges(b+1)) & true(size(errA)); else, in = true(size(errA)); end
  ok = in & ~isnan(errA) & ~isnan(errB);
  s = dieboldMariano(d(:, b));
  V(b, :) = [s.n, nnz(ok), 1e4*sqrt(mean(errA(ok).^2)), 1e4*sqrt(mean(errB(ok).^2)), 1e8*s.dBar, s.DM, s.alpha, s.p, s.lag];
  if hasEur
    sE = dieboldMariano(dE(:, b));
    imp = dmImprovement(sE.dBar);
    W(b, :) = [imp, dmImprovement(sE.dBar - 1.96*sE.se), dmImprovement(sE.dBar + 1.96*sE.se), 1000*imp, imp/0.01];
  end
end
tab = [table(band, 'VariableNames', {'band'}), array2table(V, 'VariableNames', ...
  {'dagar', 'obs', 'RMSE_A_bp', 'RMSE_B_bp', 'dBar_bp2', 'DM', 'alpha', 'p', 'lag'})];
if hasEur
  tab = [tab, array2table(W, 'VariableNames', {'imp_eur_t', 'imp_lo_eur_t', 'imp_hi_eur_t', 'imp_eur_kontrakt', 'imp_prissteg'})];
end
tab = tab(V(:, 2) > 0, :);
end

function s = shape(fEval, c, tEnd)
% Formmått för en kurva f på [0, tEnd], f i bp:
% [totalvariation (dagligt rutnät), krökning (månadsrutnät), antal extrempunkter, spann, min, max]
f = 1e4*fEval(c, (0:1/365:tEnd)');
h = 1/12;
fm = 1e4*fEval(c, (0:h:tEnd)');
d2 = diff(fm, 2) / h^2;
df = diff(fm); df(abs(df) < 1e-2) = 0;               % under 0,01 bp räknas som platt
sg = sign(df); sg = sg(sg ~= 0);
s = [sum(abs(diff(f))), sum(d2.^2)*h, nnz(diff(sg) ~= 0), max(f) - min(f), min(f), max(f)];
end

function [mad, rmsd] = dayChange(X, msk)
% Medel |X_t - X_{t-1}| och RMS över dagar (båda i msk) och kolumner, i bp
dX = diff(X, 1, 1);
dX = dX(msk(2:end) & msk(1:end-1), :);
v = dX(~isnan(dX));
mad = 1e4*mean(abs(v)); rmsd = 1e4*sqrt(mean(v.^2));
end

function r = pc(x, y)
% Pearsons korrelation utan NaN
ok = ~isnan(x) & ~isnan(y);
if nnz(ok) < 3, r = NaN; return; end
c = corrcoef(x(ok), y(ok)); r = c(1, 2);
end

function tab = meanTab(X, masks, labels, colNames, fun)
% En rad per mask (dagar), fun över raderna för varje kolumn i X
V = nan(numel(masks), size(X, 2));
for r = 1:numel(masks), V(r, :) = fun(X(masks{r}, :)); end
tab = [table(string(labels(:)), 'VariableNames', {'period'}), array2table(V, 'VariableNames', colNames)];
end

function M = dayMat(x, info, nO)
% Fel per (dag, OIS) som matris dagar x löptid, för dmLossDiff (som tuneGR)
[~, ~, d] = unique(info.day);
M = accumarray([d, info.tenor], x, [max(d), nO], @(v) v(1), NaN);
end
