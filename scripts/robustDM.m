%% robustDM.m - Hur robust är utvärderingen i runDM? (futures, rapport 4.6)
% Prövar Diebold-Mariano-jämförelsen av splinen mot referensmetoderna
% (bootstrap, diskretiserad) på tre sätt, på testperioden om inget annat
% sägs:
%   A. Newey-West-lags: DM och α med L = regeln, 10, 20 och 40. Ändringar i
%      förlustskillnaden kan vara i flera veckor, och α ska hålla även när
%      längre beroende tillåts.
%   B. Bid-ask-spreaden: storleken på skillnaden mellan metoderna jämfört
%      med halva spreaden, alltså den osäkerhet marknaden själv har i
%      priset, och andelen modellpriser som ligger inom bid-ask.
%   C. Inflytelserika dagar och delperioder: de 20 dagar med störst |d_t|,
%      hur mycket av Σd_t de största dagarna står för, DM utan dem, och DM
%      per halvår (träningsperioden som kontroll).
% Samma gemensamma mask (dmMask), förlustdifferens (dmLossDiff) och
% euromått (dmImprovement, fel i €/t som F̄(1 - exp(-err))) som runDM.
%
% Läser results.mat, results_boot.mat och results_disc.mat (kör runModel,
% runBootstrap och runDisc först). Bud och sälj (BID, ASK) läses med
% loadData första gången (ett par minuter) och cachas i data/eua_bidask.mat;
% ta bort filen efter nya data. Kan köras från vilken mapp som helst.
%
% Skriver ut tabellerna och en kort sammanfattning, sparar allt i
% results/robustDM.mat och figuren fig34_dm_spread.png (splinens fördel
% delat med halva bid-ask-spreaden per löptidsband).

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end

%% Data och resultat
% Bud och sälj, samma rader och kolumner som data.fut.price
bidAskFile = fullfile(par.root, 'data', 'eua_bidask.mat');
if isfile(bidAskFile)
  load(bidAskFile, 'bidAsk');
else
  fprintf('Läser BID och ASK ur %s (ett par minuter)...\n', par.dataFile);
  oisFile = par.oisFile;
  if ~isfile(oisFile), oisFile = ''; end
  raw = loadData(par.dataFile, oisFile, par.oisField, {'BID', 'ASK'});
  bidAsk = struct('dates', raw.dates, 'ric', {raw.fut.ric}, ...
                  'BID', raw.fut.extra.BID, 'ASK', raw.fut.extra.ASK);
  save(bidAskFile, 'bidAsk');
  clear raw
end
if ~isequal(bidAsk.dates, data.dates) || ~isequal(bidAsk.ric, data.fut.ric)
  error('robustDM:bidAsk', ['%s stämmer inte med data (dagar eller kontrakt). ' ...
        'Ta bort filen och kör igen.'], bidAskFile);
end

mth = struct('name', {'bootstrap', 'diskretiserad'}, 'file', {'results_boot.mat', 'results_disc.mat'});
spline = load(fullfile(par.resultsDir, 'results.mat'), 'curveR', 'err');
for m = 1:numel(mth)
  f = fullfile(par.resultsDir, mth(m).file);
  if ~isfile(f)
    error('robustDM:file', '%s saknas. Kör runModel, runBootstrap och runDisc först.', f);
  end
  mth(m).res = load(f, 'curveR', 'err');
end

% Gemensam mask som i runDM
[ok, solvedAll] = dmMask({spline.err, mth(1).res.err, mth(2).res.err}, ...
                         {spline.curveR, mth(1).res.curveR, mth(2).res.curveR});
fprintf('%d av %d dagar borttagna: steg 1 inte löst för minst en metod.\n', ...
        nnz(~solvedAll), numel(solvedAll));

dates = data.dates;
test = dates > par.trainEnd;
nTest = nnz(test & solvedAll);
T = days(data.fut.expiry - dates) / 365;            % K x nF löptid [år]
tick = 0.01;                                        % €/t per prissteg (ICE)

% Fel i ln F och i €/t (F̄ - F̂ = F̄(1 - exp(-err))), NaN utanför masken
Fbar = data.fut.price;
errS = spline.err; errS(~ok) = NaN;
eurS = Fbar .* (1 - exp(-errS));
for m = 1:numel(mth)
  e = mth(m).res.err; e(~ok) = NaN;
  mth(m).err = e;
  mth(m).eur = Fbar .* (1 - exp(-e));
end

% Halva bid-ask-spreaden i €/t, giltig om 0 < BID < ASK och inom masken
halfSpread = (bidAsk.ASK - bidAsk.BID) / 2;
validSpread = ok & bidAsk.BID > 0 & bidAsk.ASK > bidAsk.BID;

% Löptidsband som i runDM (par.dmBands) plus "alla" sist. Bara band med
% observationer i testperioden visas.
edges = par.dmBands;
nB = numel(edges) - 1;
bandName = [arrayfun(@(lo, hi) string(sprintf('%s–%s år', svNum(lo, '%g'), svNum(hi, '%g'))), ...
  edges(1:end-1)', edges(2:end)'); "alla"];
inBand = @(b) (b > nB) | (T >= edges(min(b, nB)) & T < edges(min(b, nB) + 1));
rows = nB + 1;
for b = nB:-1:1
  if any(ok & inBand(b) & test, 'all'), rows = [b, rows]; end %#ok<AGROW>
end
nR = numel(rows);
period = periodStr(dates(test));

% Daglig förlustdifferens per band och "alla", hela perioden: d i ln F²,
% dE i (€/t)², dEv i (€/t)² bara på observationer med giltig spread
eurSv = eurS; eurSv(~validSpread) = NaN;
for m = 1:numel(mth)
  mth(m).d = [dmLossDiff(errS, mth(m).err, T, edges), dmLossDiff(errS, mth(m).err, T, [0 inf])];
  mth(m).dE = [dmLossDiff(eurS, mth(m).eur, T, edges), dmLossDiff(eurS, mth(m).eur, T, [0 inf])];
  eurRv = mth(m).eur; eurRv(~validSpread) = NaN;
  mth(m).dEv = [dmLossDiff(eurSv, eurRv, T, edges), dmLossDiff(eurSv, eurRv, T, [0 inf])];
end

%% A. Newey-West-lags
Lset = {[], 10, 20, 40};                            % [] = regeln i dieboldMariano
fprintf('\n=== A. Newey-West-lags, testperioden %s ===\n', period);
fprintf('L = regeln floor(4(n/100)^(2/9)) (kolumnen L_rule), 10, 20 och 40 dagar.\n');
for m = 1:numel(mth)
  DM = nan(nR, numel(Lset)); alpha = DM; lagRule = nan(nR, 1);
  for i = 1:nR
    for l = 1:numel(Lset)
      s = dieboldMariano(mth(m).d(test, rows(i)), Lset{l});
      DM(i, l) = s.DM; alpha(i, l) = s.alpha;
      if l == 1, lagRule(i) = s.lag; end
    end
  end
  tab = table(bandName(rows), lagRule, ...
    DM(:, 1), alpha(:, 1), DM(:, 2), alpha(:, 2), DM(:, 3), alpha(:, 3), DM(:, 4), alpha(:, 4), ...
    'VariableNames', {'band', 'L_rule', 'DM_rule', 'alpha_rule', 'DM_L10', 'alpha_L10', ...
                      'DM_L20', 'alpha_L20', 'DM_L40', 'alpha_L40'});
  fprintf('\n--- spline mot %s ---\n', mth(m).name);
  disp(roundTable(tab, 3));
  robust.(mth(m).name).lags = tab;
end

%% B. Jämförelse med bid-ask-spreaden
% imp_eur_t räknas som i runDM på alla observationer i masken, och
% imp_eur_t_valid bara på observationer med giltig spread (samma underlag
% som spreaden). Kvoten använder imp_eur_t_valid. inside_* är andelen
% observationer (med giltig spread) där |F̄ - F*| <= halva spreaden.
fprintf('\n=== B. Jämförelse med halva bid-ask-spreaden, testperioden %s ===\n', period);
fprintf('Giltig spread: 0 < BID < ASK, inom den gemensamma masken. Belopp i €/t om inget annat anges.\n');
for m = 1:numel(mth)
  v = nan(nR, 13);
  for i = 1:nR
    b = rows(i);
    obs = ok & inBand(b) & test;
    val = validSpread & inBand(b) & test;
    h = halfSpread(val);
    impAll = dmImprovement(dieboldMariano(mth(m).dE(test, b)).dBar);
    impVal = dmImprovement(dieboldMariano(mth(m).dEv(test, b)).dBar);
    v(i, :) = [nnz(obs), nnz(val) / nnz(obs), median(h), mean(h), median(h) / tick, mean(h) / tick, ...
      sqrt(mean(eurS(obs).^2)), sqrt(mean(mth(m).eur(obs).^2)), impAll, impVal, ...
      abs(impVal) / median(h), mean(abs(eurS(val)) <= h), mean(abs(mth(m).eur(val)) <= h)];
  end
  tab = array2table(v, 'VariableNames', {'nObs', 'coverage', 'halfSpreadMed', 'halfSpreadMean', ...
    'halfSpreadMed_ticks', 'halfSpreadMean_ticks', 'RMSE_spline', 'RMSE_ref', 'imp_eur_t', ...
    'imp_eur_t_valid', 'ratio_imp_halfSpread', 'inside_spline', 'inside_ref'});
  tab = [table(bandName(rows), 'VariableNames', {'band'}), tab]; %#ok<AGROW>
  fprintf('\n--- spline mot %s ---\n', mth(m).name);
  disp(roundTable(tab, 3));
  robust.(mth(m).name).spread = tab;
end

%% C. Inflytelserika dagar och delperioder (raden "alla")
fprintf('\n=== C. Inflytelserika dagar och delperioder, raden "alla" ===\n');
iTest = find(test);
for m = 1:numel(mth)
  dT = mth(m).d(test, end);                         % ln F², testdagarna
  dET = mth(m).dE(test, end);                       % (€/t)²
  have = ~isnan(dT);
  [~, order] = sort(abs(dT), 'descend', 'MissingPlacement', 'last');
  order = order(1:nnz(have));

  % De 20 dagarna med störst |d_t|, bara för spline mot bootstrap. Det
  % kontrakt som bidrar mest är det med störst bidrag (e_A² - e_B²)/n_t i
  % samma riktning som d_t.
  if m == 1
    nTop = min(20, numel(order));
    top = table('Size', [nTop 9], 'VariableTypes', {'datetime', 'double', 'double', 'string', ...
      'datetime', 'double', 'double', 'double', 'double'}, 'VariableNames', {'date', 'd_bp2', ...
      'd_eur2', 'ric', 'expiry', 'T_years', 'contrib_bp2', 'err_spline_bp', 'err_ref_bp'});
    for i = 1:nTop
      k = iTest(order(i));
      cols = find(ok(k, :));
      contrib = (errS(k, cols).^2 - mth(m).err(k, cols).^2) / numel(cols);
      [~, jj] = max(sign(dT(order(i))) * contrib);
      j = cols(jj);
      top(i, :) = {dates(k), 1e8 * dT(order(i)), dET(order(i)), string(data.fut.ric{j}), ...
        data.fut.expiry(j), T(k, j), 1e8 * contrib(jj), 1e4 * errS(k, j), 1e4 * mth(m).err(k, j)};
    end
    fprintf('\n--- spline mot %s: de %d testdagarna med störst |d_t| ---\n', mth(m).name, nTop);
    fprintf('d i bp² (ln F) och (€/t)², kontraktet som bidrar mest den dagen, fel i bp.\n');
    disp(roundTable(top, 3));
    robust.topDays = top;
  end

  % Andel av Σd_t från de största dagarna
  pShare = [0.01; 0.05; 0.10];
  nDays = ceil(pShare * numel(order));
  share = arrayfun(@(k) sum(dT(order(1:k))) / sum(dT(have)), nDays);
  shareTab = table(pShare, nDays, share, 'VariableNames', {'topFraction', 'days', 'shareOfSum'});

  % DM, α och imp_eur_t utan de 1 % respektive 5 % största dagarna
  pDrop = [0; 0.01; 0.05];
  exclTab = table('Size', [3 5], 'VariableTypes', {'string', 'double', 'double', 'double', 'double'}, ...
    'VariableNames', {'sample', 'days', 'DM', 'alpha', 'imp_eur_t'});
  exclName = ["alla dagar"; "utan största 1 %"; "utan största 5 %"];
  for i = 1:numel(pDrop)
    drop = order(1:ceil(pDrop(i) * numel(order)));
    dd = dT; dd(drop) = NaN;
    dE = dET; dE(drop) = NaN;
    s = dieboldMariano(dd);
    exclTab(i, :) = {exclName(i), s.n, s.DM, s.alpha, dmImprovement(dieboldMariano(dE).dBar)};
  end

  % Per halvår, testperioden och träningsperioden (kontroll)
  halfTab = table('Size', [0 6], 'VariableTypes', {'string', 'string', 'double', 'double', 'double', 'double'}, ...
    'VariableNames', {'period', 'kind', 'days', 'DM', 'alpha', 'imp_eur_t'});
  for y = year(dates(1)):year(dates(end))
    for hy = 1:2
      sel = year(dates) == y & (month(dates) <= 6) == (hy == 1) & solvedAll;
      if ~any(sel), continue; end
      if all(test(sel)), kind = "test"; elseif ~any(test(sel)), kind = "träning (kontroll)"; else, kind = "blandad"; end
      s = dieboldMariano(mth(m).d(sel, end));
      halfTab(end+1, :) = {sprintf("%d H%d", y, hy), kind, s.n, s.DM, s.alpha, ...
        dmImprovement(dieboldMariano(mth(m).dE(sel, end)).dBar)}; %#ok<SAGROW>
    end
  end

  fprintf('\n--- spline mot %s ---\n', mth(m).name);
  fprintf('Andel av Σd_t (test) från dagarna med störst |d_t|:\n');
  disp(roundTable(shareTab, 3));
  fprintf('DM, α och imp_eur_t (€/t) utan de största dagarna (test):\n');
  disp(roundTable(exclTab, 3));
  fprintf('Per halvår (testperioden och träningsperioden som kontroll):\n');
  disp(roundTable(halfTab, 3));
  robust.(mth(m).name).share = shareTab;
  robust.(mth(m).name).excl = exclTab;
  robust.(mth(m).name).halfYear = halfTab;
end

%% Sammanfattning
B = robust.bootstrap; D = robust.diskretiserad;
alla = @(tab) tab(tab.band == "alla", :);
fmtA = @(x) strjoin(arrayfun(@(a) svNum(a, '%.2f'), x, 'UniformOutput', false), '/');
lagsB = alla(B.lags); lagsD = alla(D.lags);
sprB = alla(B.spread); sprD = alla(D.spread);
testHalfB = B.halfYear(B.halfYear.kind == "test", :);
testHalfD = D.halfYear(D.halfYear.kind == "test", :);
trainHalfB = B.halfYear(B.halfYear.kind == "träning (kontroll)", :);
trainHalfD = D.halfYear(D.halfYear.kind == "träning (kontroll)", :);
summary = strings(0, 1);
summary(end+1) = sprintf('α (alla, test, %d dagar) med L = %d/10/20/40: bootstrap %s, diskretiserad %s.', ...
  nTest, lagsB.L_rule, fmtA([lagsB.alpha_rule lagsB.alpha_L10 lagsB.alpha_L20 lagsB.alpha_L40]), ...
  fmtA([lagsD.alpha_rule lagsD.alpha_L10 lagsD.alpha_L20 lagsD.alpha_L40]));
summary(end+1) = sprintf('Halva bid–ask-spreaden (alla): median %s €/t (%s prissteg), medel %s €/t; giltig spread för %s %% av observationerna.', ...
  svNum(sprB.halfSpreadMed, '%.3f'), svNum(sprB.halfSpreadMed_ticks, '%.1f'), ...
  svNum(sprB.halfSpreadMean, '%.3f'), svNum(100 * sprB.coverage, '%.0f'));
summary(end+1) = sprintf('Splinens fördel (alla, giltig spread): %s €/t mot bootstrap (%s × halva spreaden), %s €/t mot diskretiserad (%s ×).', ...
  svNum(-sprB.imp_eur_t_valid, '%.3f'), svNum(sprB.ratio_imp_halfSpread, '%.2f'), ...
  svNum(-sprD.imp_eur_t_valid, '%.3f'), svNum(sprD.ratio_imp_halfSpread, '%.2f'));
summary(end+1) = sprintf('Modellpris inom bid–ask (alla): spline %s %%, bootstrap %s %%, diskretiserad %s %%.', ...
  svNum(100 * sprB.inside_spline, '%.0f'), svNum(100 * sprB.inside_ref, '%.0f'), svNum(100 * sprD.inside_ref, '%.0f'));
summary(end+1) = sprintf('De 1/5/10 %% största dagarna står för %s %% av Σd_t mot bootstrap och %s %% mot diskretiserad.', ...
  strjoin(arrayfun(@(x) svNum(100 * x, '%.0f'), B.share.shareOfSum, 'UniformOutput', false), '/'), ...
  strjoin(arrayfun(@(x) svNum(100 * x, '%.0f'), D.share.shareOfSum, 'UniformOutput', false), '/'));
summary(end+1) = sprintf('Utan de 1 %%/5 %% största dagarna: α = %s (bootstrap), %s (diskretiserad).', ...
  fmtA(B.excl.alpha(2:3)'), fmtA(D.excl.alpha(2:3)'));
summary(end+1) = sprintf('α per halvår, test (%s): bootstrap %s, diskretiserad %s.', ...
  strjoin(testHalfB.period, ', '), fmtA(testHalfB.alpha'), fmtA(testHalfD.alpha'));
summary(end+1) = sprintf('Kontroll, träning (%s – %s, %d halvår): α bootstrap %s, diskretiserad %s.', ...
  trainHalfB.period(1), trainHalfB.period(end), height(trainHalfB), fmtA(trainHalfB.alpha'), fmtA(trainHalfD.alpha'));
fprintf('\n=== Sammanfattning ===\n');
fprintf('%s\n', summary);
robust.summary = summary;

robust.period = period;
robust.bandEdges = edges;
save(fullfile(par.resultsDir, 'robustDM.mat'), 'robust');
fprintf('\nSparat: %s\n', fullfile(par.resultsDir, 'robustDM.mat'));

%% 34. Splinens fördel jämfört med halva bid-ask-spreaden, testperioden
% Splinens fördel delat med medianen av halva spreaden i bandet, en stapel
% per jämförelse, samma band, färger och mellanrum före "alla" som fig33
% (plotDM). Fördelen är -imp_eur_t_valid, räknad bara på observationer med
% giltig spread, så att täljare och nämnare har samma underlag; positivt =
% splinen bättre. Den streckade linjen vid 1 är en skillnad lika stor som
% halva spreaden: en stapel under linjen är en skillnad som är mindre än
% marknadens egen osäkerhet i priset. Värdet står vid varje stapel så att
% även de små staplarna går att läsa.
cmpColor = {[244 114 48]/255, [0 184 148]/255};    % #f47230, #00b894 (som fig33)
ratio = [-B.spread.imp_eur_t_valid, -D.spread.imp_eur_t_valid] ./ B.spread.halfSpreadMed;  % samma spread för båda
x = [1:nR-1, nR + 0.5];                             % mellanrum före "alla"

fig = newFigure(1000, 480);
ax = axes(fig); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
hb = bar(ax, x, ratio, 0.8, 'EdgeColor', 'none');
for c = 1:2, hb(c).FaceColor = cmpColor{c}; end
yline(ax, 0, 'Color', [0.3 0.3 0.3]);
yline(ax, 1, '--', '= halva bid–ask-spreaden', 'Color', [0.2 0.2 0.2], ...
  'LabelHorizontalAlignment', 'right', 'LabelVerticalAlignment', 'top', 'FontSize', 9);
xline(ax, nR - 0.25, ':', 'Color', [0.6 0.6 0.6]);  % skiljer banden från "alla"

% y-axeln från strax under det minsta värdet till lite över 1 (referenslinjen)
yl = [min([ratio(:); 0]) - 0.08, max([ratio(:); 1]) + 0.25];
ylim(ax, yl);
off = 0.015 * diff(yl);
xc = vertcat(hb.XEndPoints)';                       % nR x jämförelse
for c = 1:2
  for i = 1:nR
    if isnan(ratio(i, c)), continue; end
    if ratio(i, c) >= 0
      text(ax, xc(i, c), ratio(i, c) + off, svNum(ratio(i, c), '%.2f'), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
    else
      text(ax, xc(i, c), ratio(i, c) - off, svNum(ratio(i, c), '%.2f'), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 8);
    end
  end
end
xticks(ax, x); xticklabels(ax, bandName(rows));
xlim(ax, [x(1) - 0.6, x(end) + 0.6]);
yticklabels(ax, arrayfun(@(v) svNum(v, '%g'), yticks(ax), 'UniformOutput', false));   % decimalkomma
ylabel(ax, 'Splinens fördel / halva bid–ask-spreaden');
title(ax, 'Splinens fördel jämfört med halva bid–ask-spreaden');
subtitle(ax, sprintf('futures, testperioden %s (%d dagar)', period, nTest));
legend(hb, {mth.name}, 'Location', 'northwest');
ax.Toolbar.Visible = 'off';                         % annars varnar exportgraphics för verktygsfältet
exportgraphics(fig, fullfile(par.resultsDir, 'fig34_dm_spread.png'), 'Resolution', 300);
fprintf('Sparat: %s\n', fullfile(par.resultsDir, 'fig34_dm_spread.png'));

function tab = roundTable(tab, nd)
% Avrundar tabellens numeriska kolumner till nd decimaler för utskriften
% (tabellerna sparas oavrundade)
for v = tab.Properties.VariableNames
  if isnumeric(tab.(v{1})), tab.(v{1}) = round(tab.(v{1}), nd); end
end
end

function s = periodStr(d)
% "2025-01-02 – 2026-12-02", "inga dagar" om tomt
if isempty(d), s = 'inga dagar'; return; end
s = sprintf('%s – %s', string(d(1), 'yyyy-MM-dd'), string(d(end), 'yyyy-MM-dd'));
end

function s = svNum(x, fmt)
% Svensk decimalkomma i stället för punkt
s = strrep(sprintf(fmt, x), '.', ',');
end

function fig = newFigure(w, h)
% Ny figur med ljust tema (så att sparade bilder fungerar i rapporten)
fig = figure('Position', [100 100 w h]);
try theme(fig, 'light'); catch, end      % theme finns från R2025a
end
