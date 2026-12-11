%% analyzeErrors.m - Undersöker leave-one-out-felet för futures (issue #14)
% Leave-one-out-felet (runModel) är lägre på testperioden (2025-2026) än på
% träningsperioden (2021-05 - 2024-12), 7,8 bp mot 14,5 bp (modellen efter #26).
% Skriptet undersöker om det beror på marknadsoro under träningsperioden (2022-2023)
% eller på fel i modellen/datan.
%
% Läser results/results.mat (från runModel) och data (via getData, som i
% runModel). Ändrar inga befintliga filer, sparar bara nya figurer i
% results/.
%
%   1. RMSE i ln F [bp] per år och löptidsband (<1, 1-3, 3-5 år),
%      uppdelat på december- och övriga kontrakt
%   2. Daglig RMSE mot 20-dagars volatilitet i ln S, och RMSE/volatilitet
%      per år
%   3. De 20 största felen, och de 10 kontrakt med högst RMSE totalt
%   4. Perioder med förhöjt fel flera veckor i rad, och vilket kontrakt
%      som bidrar mest
%   5. Testperioden, övriga månader, löptid 3-5 år: detaljer per kontrakt
%   6. Augustikontrakt: fel precis efter notering mot resten av livstiden
%      (hypotes: nynoterade kontrakt är felprissatta de första veckorna)
%   7. Känslighet för brytdatumet: träning/test vid olika årsskiften, lika
%      långa halvor och expanderande fönster (samma err, ingen ny skattning)

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end

resFile = fullfile(par.resultsDir, 'results.mat');
if ~isfile(resFile)
  error('analyzeErrors:file', '%s saknas. Kör runModel.m först.', resFile);
end
res = load(resFile, 'err');
err = res.err;                                  % K x nF, ln F, NaN utanför leave-one-out

T = days(data.fut.expiry - data.dates) / 365;    % K x nF löptid [år] (broadcast, som i plotResults)
test = data.dates > par.trainEnd;                % K x 1
dec = month(data.fut.expiry) == 12;              % 1 x nF, decemberkontrakt (mest likvida)
yr = year(data.dates);                           % K x 1
years = unique(yr);
nY = numel(years);
K = numel(data.dates);

%% 1. RMSE i ln F [bp] per år och löptidsband, uppdelat på dec/övriga
edges = [0 1 3 5 Inf];                           % bandgränser: <1, 1-3, 3-5, >=5 år
bandNames  = {'lt1', '1_3', '3_5', 'ge5'};       % kolumnnamn (giltiga MATLAB-namn)
bandLabels = {'<1 år', '1-3 år', '3-5 år', '>=5 år'};   % för utskrift
groups = struct('name', {'dec', 'ovr'}, 'label', {'december', 'övriga'}, 'mask', {dec, ~dec});

cellStr = @(rmse, n) sprintf('%.1f (n=%d)', rmse, n);
tab1 = table(years, 'VariableNames', {'ar'});
for b = 1:numel(edges) - 1
  inBand = T >= edges(b) & T < edges(b+1);       % K x nF
  for g = 1:numel(groups)
    vals = cell(nY, 1);
    for y = 1:nY
      e = err(inBand & (yr == years(y)) & groups(g).mask);
      vals{y} = cellStr(1e4*sqrt(mean(e.^2, 'omitnan')), nnz(~isnan(e)));
    end
    tab1.([groups(g).name '_' bandNames{b}]) = vals;
  end
end
fprintf('Leave-one-out-fel futures, RMSE i ln F [bp] per år och löptidsband (n = antal fel)\n');
fprintf('Kolumner: %s_<band>/%s_<band>, band = %s\n', groups(1).name, groups(2).name, strjoin(bandLabels, ', '));
disp(tab1);

%% 2. Daglig RMSE mot 20-dagars volatilitet i ln S
logRet = [NaN; diff(log(data.spot))];                 % K x 1, dagens avkastning (NaN första dagen)
volDaily = movstd(logRet, [19 0], 'omitnan', 'Endpoints', 'fill');   % trailing 20-dagarsfönster
volAnn = sqrt(252) * volDaily;                         % annualiserad, för tabellen
rmseDaily = 1e4*sqrt(mean(err.^2, 2, 'omitnan'));      % K x 1, som fig4 i plotResults

ok = ~isnan(rmseDaily) & ~isnan(volDaily);
rho = corrcoef(rmseDaily(ok), volDaily(ok));
rho = rho(1, 2);
fprintf('\nKorrelation daglig RMSE (futures, loo) mot 20-dagars volatilitet i ln S: %.2f (n=%d dagar)\n', ...
        rho, nnz(ok));

fig = figure('Position', [100 100 1100 420]);
try theme(fig, 'light'); catch, end
subplot(1, 2, 1); hold on; box on; grid on;
yyaxis left; plot(data.dates, rmseDaily); ylabel('RMSE futures [bp av ln F]');
yyaxis right; plot(data.dates, 100*volAnn); ylabel('volatilitet, annualiserad [%]');
title('Dagligt fel och volatilitet över tid');
subplot(1, 2, 2); plot(100*volAnn(ok), rmseDaily(ok), '.'); box on; grid on;
xlabel('volatilitet, annualiserad [%]'); ylabel('RMSE futures [bp av ln F]');
title(sprintf('Korrelation = %.2f', rho));
sgtitle('Dagligt leave-one-out-fel mot 20-dagars volatilitet i ln S');
exportgraphics(fig, fullfile(par.resultsDir, 'fig31_err_vol.png'));

% Per år: medel-RMSE och medel-volatilitet (annualiserad), samt kvoten
tab2 = table(years, 'VariableNames', {'ar'});
tab2.n           = arrayfun(@(y) nnz(yr == y & ok), years);
tab2.RMSE_bp     = arrayfun(@(y) mean(rmseDaily(yr == y & ok)), years);
tab2.vol_ann_pct = arrayfun(@(y) 100*mean(volAnn(yr == y & ok)), years);
tab2.kvot        = tab2.RMSE_bp ./ tab2.vol_ann_pct;
fprintf('\nDaglig RMSE och volatilitet (annualiserad) per år, med kvoten RMSE/volatilitet\n');
disp(tab2);

%% 3. De 20 största felen, och de 10 kontrakt med högst RMSE totalt
nTop = 20;
[~, idx] = sort(abs(err(:)), 'descend', 'MissingPlacement', 'last');
idx = idx(1:nTop);                                     % linjära index i err (K x nF)
[kTop, jTop] = ind2sub(size(err), idx);
topErrors = table(data.dates(kTop), data.fut.ric(jTop)', T(idx), data.fut.price(idx), 1e4*err(idx), ...
  'VariableNames', {'datum', 'kontrakt', 'loptid', 'pris', 'fel_bp'});
fprintf('\nDe %d största leave-one-out-felen (futures, ln F)\n', nTop);
disp(topErrors);

nF = numel(data.fut.ric);
nC = nan(nF, 1); rmseC = nan(nF, 1); biasC = nan(nF, 1);
for j = 1:nF
  e = err(:, j);
  nC(j) = nnz(~isnan(e));
  rmseC(j) = 1e4*sqrt(mean(e.^2, 'omitnan'));
  biasC(j) = 1e4*mean(e, 'omitnan');
end
[~, ord] = sort(rmseC, 'descend', 'MissingPlacement', 'last');
ord = ord(1:10);
topContracts = table(data.fut.ric(ord)', nC(ord), rmseC(ord), biasC(ord), ...
  'VariableNames', {'kontrakt', 'n', 'RMSE_bp', 'medelfel_bp'});
fprintf('\nDe 10 kontrakt med högst RMSE totalt (leave-one-out, alla dagar)\n');
disp(topContracts);

%% 4. Perioder med förhöjt fel flera veckor i rad
thresh = 1.5 * median(rmseDaily(~test), 'omitnan');   % tröskel ur träningsperiodens median
minRun = 10;                                           % handelsdagar, ca 2 veckor
elevated = rmseDaily > thresh;                         % NaN-dagar räknas aldrig som förhöjda

d = diff([false; elevated; false]);                    % +1 vid start, -1 vid slut av varje löp
starts = find(d == 1);
ends   = find(d == -1) - 1;
len    = ends - starts + 1;
keep   = len >= minRun;
starts = starts(keep); ends = ends(keep); len = len(keep);
nP = numel(starts);

topRic = cell(nP, 1); sharePct = nan(nP, 1); rmseWith = nan(nP, 1); rmseWithout = nan(nP, 1);
for p = 1:nP
  e = err(starts(p):ends(p), :);                       % dagarna i perioden, alla kontrakt
  sqErrC = sum(e.^2, 1, 'omitnan');                     % kvadratfel per kontrakt
  share = sqErrC / sum(sqErrC);
  [maxShare, topJ] = max(share);
  topRic{p} = data.fut.ric{topJ};
  sharePct(p) = 100*maxShare;
  rmseWith(p) = 1e4*sqrt(mean(e(:).^2, 'omitnan'));
  eWithout = e(:, [1:topJ-1, topJ+1:nF]);
  rmseWithout(p) = 1e4*sqrt(mean(eWithout(:).^2, 'omitnan'));
end
tab4 = table(data.dates(starts), data.dates(ends), len, topRic, sharePct, rmseWith, rmseWithout, ...
  'VariableNames', {'start', 'slut', 'handelsdagar', 'kontrakt', 'andel_kvadratfel_pct', 'RMSE_med_bp', 'RMSE_utan_bp'});
fprintf('\nPerioder med förhöjt fel (>= %d handelsdagar i rad över %.1f bp, 1,5x träningsmedian)\n', minRun, thresh);
disp(tab4);

fig = figure('Position', [100 100 1100 420]);
try theme(fig, 'light'); catch, end
hold on; box on; grid on;
for p = 1:nP
  xregion(data.dates(starts(p)), data.dates(ends(p)), 'FaceColor', [0.85 0.33 0.1], 'FaceAlpha', 0.15);
end
plot(data.dates, rmseDaily, 'Color', [0 0.45 0.74]);
yline(thresh, '--', sprintf('1,5 x träningsmedian = %.1f bp', thresh));
ylabel('RMSE futures [bp av ln F]');
title(sprintf('Dagligt fel, perioder med förhöjt fel (>= %d handelsdagar i rad) markerade', minRun));
exportgraphics(fig, fullfile(par.resultsDir, 'fig32_err_periods.png'));

% Platån jul-okt 2025 låg strax under tröskeln ovan och kom inte med som
% egen period, men syns i rmseDaily. Samma analys (andel av kvadratfelet,
% RMSE med/utan) för de 5 mest bidragande kontrakten, med fast datumintervall.
plateau = data.dates >= datetime(2025, 7, 1) & data.dates <= datetime(2025, 10, 31);
ePl = err(plateau, :);
sqErrPl = sum(ePl.^2, 1, 'omitnan');
[~, ordPl] = sort(sqErrPl, 'descend');
top5 = ordPl(1:5);
rmseBasePl = 1e4*sqrt(mean(ePl(:).^2, 'omitnan'));
rmseWithoutPl = nan(5, 1);
for i = 1:5
  j = top5(i);
  eWithoutPl = ePl(:, [1:j-1, j+1:nF]);
  rmseWithoutPl(i) = 1e4*sqrt(mean(eWithoutPl(:).^2, 'omitnan'));
end
tabPlateau = table(data.fut.ric(top5)', 100*sqErrPl(top5)'/sum(sqErrPl), repmat(rmseBasePl, 5, 1), rmseWithoutPl, ...
  'VariableNames', {'kontrakt', 'andel_kvadratfel_pct', 'RMSE_med_bp', 'RMSE_utan_bp'});
fprintf('\nPlatån 2025-07-01 - 2025-10-31: de 5 kontrakt med störst andel av kvadratfelet\n');
disp(tabPlateau);

%% 5. Testperioden, övriga månader (ej december), löptid 3-5 år
% contractBreakdown (lokal funktion, se filens slut) ger per kontrakt: n,
% RMSE, medelfel och första/sista datum med fel, för en given K x nF-mask.
in5 = test & ~dec & T >= 3 & T < 5;                    % K x nF
hasErr5 = in5 & ~isnan(err);
tab5 = contractBreakdown(hasErr5, data, err);
fprintf('\nTestperioden, övriga månader (ej december), löptid 3-5 år: %d fel, %d kontrakt\n', ...
        nnz(hasErr5), height(tab5));
disp(tab5);

% Samma uppdelning för punkt 1-tabellens ovr_3_5-ruta (övriga, 3-5 år) år
% 2022-2024, för att se vilka kontrakt som ligger bakom n=0-4 per år där.
band35 = T >= 3 & T < 5;
for y = [2022 2023 2024]
  mask = band35 & ~dec & (yr == y) & ~isnan(err);
  tabY = contractBreakdown(mask, data, err);
  fprintf('\nÖvriga kontrakt, 3-5 år, %d (punkt 1, ovr_3_5): %d fel, %d kontrakt\n', y, nnz(mask), height(tabY));
  disp(tabY);
end

%% 6. Nynoterade kontrakt: fel precis efter notering mot resten av livstiden
% Hypotes: nynoterade kontrakt är felprissatta de första veckorna, inte bara
% augustikontrakten (2022 syns effekten i stället i H5). Tar med alla
% kontrakt vars första pris kommer efter 2021-06-01 (så att serien har en
% "notering" att mäta från) och som har minst 1 år kvar till förfall vid
% första pris (så att korta månadskontrakt nära förfall inte kommer med).
% Per kontrakt: första handelsdag med pris, och RMSE/medelfel för felen
% under de första 20/60/120 handelsdagarna efter det, jämfört med resten av
% kontraktets fel ("rest"). Sedan en sammanfattning per förfallomånad.
windows = [20 60 120];
monthNames = {'jan', 'feb', 'mar', 'apr', 'maj', 'jun', 'jul', 'aug', 'sep', 'okt', 'nov', 'dec'};
rows = struct('kontrakt', {}, 'forfallomanad', {}, 'forsta_dag', {}, 'fonster_dagar', {}, ...
  'n_fonster', {}, 'RMSE_fonster_bp', {}, 'medelfel_fonster_bp', {}, ...
  'n_rest', {}, 'RMSE_rest_bp', {}, 'medelfel_rest_bp', {});
for j = 1:nF
  k0 = find(~isnan(data.fut.price(:, j)), 1);          % första handelsdag med pris
  if isempty(k0) || data.dates(k0) <= datetime(2021, 6, 1), continue; end
  if days(data.fut.expiry(j) - data.dates(k0)) / 365 < 1, continue; end   % minst 1 år kvar
  daysSince = (1:K)' - k0;                             % handelsdagar sedan första pris (0 = den dagen)
  hasErrJ = ~isnan(err(:, j));
  for w = windows
    inWin  = hasErrJ & daysSince >= 0 & daysSince < w;
    inRest = hasErrJ & daysSince >= w;
    if ~any(inWin) && ~any(inRest), continue; end
    eWin = err(inWin, j); eRest = err(inRest, j);
    rows(end+1) = struct('kontrakt', data.fut.ric{j}, 'forfallomanad', month(data.fut.expiry(j)), ...   %#ok<AGROW>
      'forsta_dag', data.dates(k0), 'fonster_dagar', w, 'n_fonster', numel(eWin), ...
      'RMSE_fonster_bp', 1e4*sqrt(mean(eWin.^2, 'omitnan')), ...
      'medelfel_fonster_bp', 1e4*mean(eWin, 'omitnan'), ...
      'n_rest', numel(eRest), 'RMSE_rest_bp', 1e4*sqrt(mean(eRest.^2, 'omitnan')), ...
      'medelfel_rest_bp', 1e4*mean(eRest, 'omitnan'));
  end
end
tab6 = struct2table(rows);
fprintf('\nNynoterade kontrakt (första pris efter 2021-06-01, >= 1 år kvar då): fel de första\n');
fprintf('20/60/120 handelsdagarna efter första pris mot resten av livstiden\n');
disp(tab6);

% Sammanfattning per förfallomånad, fönster = 20 dagar: medel-RMSE över
% kontrakten i den månaden, fönster mot resten
sel = tab6.fonster_dagar == 20;
months = unique(tab6.forfallomanad(sel));
nKontrakt = arrayfun(@(m) nnz(sel & tab6.forfallomanad == m), months);
rmseFonster = arrayfun(@(m) mean(tab6.RMSE_fonster_bp(sel & tab6.forfallomanad == m)), months);
rmseRest = arrayfun(@(m) mean(tab6.RMSE_rest_bp(sel & tab6.forfallomanad == m)), months);
tab6Month = table(string(monthNames(months))', nKontrakt, rmseFonster, rmseRest, ...
  'VariableNames', {'forfallomanad', 'n_kontrakt', 'RMSE_fonster20_bp_medel', 'RMSE_rest_bp_medel'});
fprintf('\nSammanfattning per förfallomånad (fönster 20 dagar), medel-RMSE över kontrakten\n');
disp(tab6Month);

%% 7. Känslighet för brytdatumet mellan träning och test
% Använder err från runModel som den är: ingen ny skattning, vikter och
% lambda är fasta som i config.m. Punkten visar alltså bara hur jämförelsen
% träning/test beror på var datan delas, inte hur lambda och vikterna
% påverkas av indelningen (de valdes på träningsperioden med tuneWeightsFut,
% se #12). RMSE poolas över alla fel i perioden (som i runModel), vol =
% medel av 20-dagars volatiliteten volAnn (punkt 2) över periodens dagar med
% fel [%], kvot = RMSE [bp] / vol [%].
hasDay = any(~isnan(err), 2);                          % K x 1, dagar med minst ett fel

% a) Brytdatum vid varje årsskifte 2021-12-31 - 2025-12-31
cuts = datetime(2021:2025, 12, 31)';
trn = data.dates <= cuts';                             % K x nCut, träning t.o.m. brytdatum
tab7a = [table(cuts, cuts == par.trainEnd, 'VariableNames', {'brytdatum', 'nuvarande'}), ...
         splitStats(trn, ~trn, err, volAnn, {'tr', 'te'})];
fprintf('\nKänslighet för brytdatumet: träning t.o.m. brytdatum, test därefter\n');
fprintf('(n = antal fel, RMSE i ln F [bp], vol = medel 20-dagars vol. ann. [%%], kvot = RMSE/vol)\n');
disp(tab7a);

% b) Lika långa perioder: dagarna med fel delas på mitten (samma antal
% handelsdagar, vid udda antal får andra halvan en dag mer)
kDays = find(hasDay);
half = floor(numel(kDays) / 2);
h1 = false(K, 1); h1(kDays(1:half)) = true;
h2 = hasDay & ~h1;
tab7b = [table(data.dates(kDays(1)), data.dates(kDays(half)), data.dates(kDays(half+1)), data.dates(kDays(end)), ...
               'VariableNames', {'h1_start', 'h1_slut', 'h2_start', 'h2_slut'}), ...
         splitStats(h1, h2, err, volAnn, {'h1', 'h2'})];
fprintf('\nLika långa perioder (%d + %d handelsdagar med fel)\n', nnz(h1), nnz(h2));
disp(tab7b);

% c) Expanderande fönster: allt före år Y mot år Y
Y = (2022:2026)';
fore = data.dates < datetime(Y', 1, 1);                % K x nY, alla dagar före år Y
inY = yr == Y';                                        % K x nY, dagarna i år Y
tab7c = [table(Y, 'VariableNames', {'Y'}), splitStats(fore, inY, err, volAnn, {'fore', 'ar'})];
fprintf('\nExpanderande fönster: allt före år Y (fore) mot år Y (ar); sista dag i datan %s\n', ...
        string(data.dates(end), 'yyyy-MM-dd'));
disp(tab7c);

function tab = contractBreakdown(mask, data, err)
% CONTRACTBREAKDOWN Per kontrakt (kolumn i err som förekommer i mask):
% antal fel, RMSE, medelfel samt första och sista datum med fel.
% mask: K x nF logical, ska redan utesluta NaN i err.
cols = find(any(mask, 1));
n = numel(cols);
nObs = nan(n, 1); rmse = nan(n, 1); bias = nan(n, 1);
firstDate = NaT(n, 1); lastDate = NaT(n, 1);
for i = 1:n
  rows = mask(:, cols(i));
  e = err(rows, cols(i));
  nObs(i) = numel(e);
  rmse(i) = 1e4*sqrt(mean(e.^2));
  bias(i) = 1e4*mean(e);
  d = data.dates(rows);
  firstDate(i) = min(d);
  lastDate(i) = max(d);
end
tab = table(data.fut.ric(cols)', nObs, rmse, bias, firstDate, lastDate, ...
  'VariableNames', {'kontrakt', 'n', 'RMSE_bp', 'medelfel_bp', 'forsta_fel', 'sista_fel'});
end

function tab = splitStats(maskA, maskB, err, volAnn, pre)
% SPLITSTATS För varje kolumn i maskA/maskB (K x nR logical, dagar): antal
% fel, RMSE [bp], medelvolatilitet [%] och kvoten RMSE/vol för period A och
% B. Kolumnnamnen börjar med pre{1}_ respektive pre{2}_.
nR = size(maskA, 2);
S = nan(nR, 8);
for i = 1:nR
  S(i, 1:4) = periodStats(maskA(:, i), err, volAnn);
  S(i, 5:8) = periodStats(maskB(:, i), err, volAnn);
end
names = {'n', 'RMSE_bp', 'vol_pct', 'kvot'};
tab = array2table(S, 'VariableNames', [strcat(pre{1}, '_', names), strcat(pre{2}, '_', names)]);
end

function s = periodStats(m, err, volAnn)
% PERIODSTATS [antal fel, RMSE i ln F [bp], medel-vol [%], RMSE/vol] för
% dagarna i m (K x 1). Volatiliteten tas över dagarna i m som har minst ett fel.
e = err(m, :);
e = e(~isnan(e));
rmse = 1e4*sqrt(mean(e.^2));
vol = 100*mean(volAnn(m & any(~isnan(err), 2) & ~isnan(volAnn)));
s = [numel(e), rmse, vol, rmse/vol];
end
