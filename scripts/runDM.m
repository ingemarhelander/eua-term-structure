%% runDM.m - Diebold-Mariano-test: splinen mot referensmetoderna (rapport 3.7, 4.6, ekv 23-24)
% Testar om skillnaden i leave-one-out-prissättningsfel mellan splinen och
% varje referensmetod (bootstrap, diskretiserad) är signifikant, med
% Newey-West-skattade standardfel för autokorrelation mellan dagar
% (dieboldMariano). Förlustdifferensen (kvadratiskt fel) räknas per dag och
% löptidsband (dmLossDiff, par.dmBands, samma gränser som fig10 (futures)
% och fig13 (OIS) i plotMethods). Bara observationer (dag, kontrakt/löptid)
% som alla tre metoderna har värde för används, och hela dagar där steg 1
% (räntekurvan) inte löstes för någon av metoderna utesluts för alla
% metoder, så att spline-mot-bootstrap och spline-mot-diskretiserad
% jämförs på exakt samma underlag (som fig10/fig13).
%
% Läser results.mat, results_boot.mat och results_disc.mat: kör runModel,
% runBootstrap och runDisc först. OIS-delen (räntekurvan) kräver dessutom
% att results.mat och results_disc.mat skapades med par.looOis = true
% (bootstrap har alltid OIS-leave-one-out); saknar diskretiserad metod
% errOis jämförs spline och bootstrap på sin egen gemensamma mask i
% stället. Kan köras från vilken mapp som helst.
%
% För futures kompletteras DM med ett mått på hur stor skillnaden är i
% euro (Söderbäck, Blomvall & Singull 2022, Entropy 24(1) 95): felen räknas
% om till €/t, F̄ - F̂ = F̄(1 - exp(-err)) med err = ln F̄ - ln F̂, på samma
% gemensamma mask, och dmImprovement(d̄) = sqrt(2/pi)*sqrt(d̄) ger den
% genomsnittliga förbättringen i €/t (negativ = splinen bättre), per
% kontrakt (par.contractSize) och i ticks (0,01 €/t). DM, alpha och p
% räknas fortfarande på felen i ln F, som i rapporten.
%
% Sparar underlaget för plotDM (testdagarnas förlustskillnad d_t för bandet
% "alla" samt DM-resultatet och euromåttet per band) i results/dm.mat.

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end

mth = struct('name', {'bootstrap', 'diskretiserad'}, 'file', {'results_boot.mat', 'results_disc.mat'});
spline = load(fullfile(par.resultsDir, 'results.mat'), 'curveR', 'err', 'errOis');
for m = 1:numel(mth)
  f = fullfile(par.resultsDir, mth(m).file);
  if ~isfile(f)
    error('runDM:file', '%s saknas. Kör runModel, runBootstrap och runDisc först.', f);
  end
  mth(m).res = load(f, 'curveR', 'err', 'errOis');
end

test = data.dates > par.trainEnd;
periods = {'test', test; 'träning (kontroll, λ valt här)', ~test};
labels = compose('%g-%g år', par.dmBands(1:end-1)', par.dmBands(2:end)');

% Gemensam mask (dmMask): observationer där alla tre metoderna har ett
% fel, och bara dagar där steg 1 (räntekurvan) löstes för alla tre. En dag
% där någon metod inte löste steg 1 blir NaN för alla metoder, överallt nedan.
curves = {spline.curveR, mth(1).res.curveR, mth(2).res.curveR};
[okFut, solvedAll] = dmMask({spline.err, mth(1).res.err, mth(2).res.err}, curves);
fprintf('%d av %d dagar borttagna: steg 1 inte löst för minst en metod.\n', ...
        nnz(~solvedAll), numel(solvedAll));

%% Futures (convenience yield, ekv 21-23)
Tfut = days(data.fut.expiry - data.dates) / 365;    % K x nF, minskar mot förfall
errSpline = spline.err; errSpline(~okFut) = NaN;
errRefFut = {mth(1).res.err, mth(2).res.err};
for m = 1:numel(mth)
  errRefFut{m}(~okFut) = NaN;
end

% Felen i euro per ton: F̄ - F̂ = F̄(1 - exp(-err)), err = ln F̄ - ln F̂
% (looFutures). Samma mask som ovan, eftersom NaN i err följer med.
Fbar = data.fut.price;
eurSpline = Fbar .* (1 - exp(-errSpline));
eurRefFut = cellfun(@(e) Fbar .* (1 - exp(-e)), errRefFut, 'UniformOutput', false);
eur = struct('contractSize', par.contractSize, 'tick', 0.01);   % tick: 0,01 €/t (ICE)

fprintf('\n=== Diebold-Mariano: futures leave-one-out ===\n');
dmFut = struct();
for m = 1:numel(mth)
  fprintf('\n--- spline mot %s ---\n', mth(m).name);
  for per = periods'
    fprintf('%s (%s):\n', per{1}, periodStr(data.dates(per{2})));
    eur.errA = eurSpline(per{2}, :); eur.errB = eurRefFut{m}(per{2}, :);
    [tab, d, raw] = dmTable(errSpline(per{2}, :), errRefFut{m}(per{2}, :), Tfut(per{2}, :), par.dmBands, labels, eur);
    disp(tab);
    if strcmp(per{1}, 'test')                     % underlag till plotDM (oavrundat), se nedan
      dmFut.(mth(m).name) = struct('d', d(:, end), 'band', raw.band, 'DM', raw.DM, ...
        'alpha', raw.alpha, 'p', raw.p, 'days', raw.days, 'lag', raw.lag, ...
        'dBarEur2', raw.dBarEur2, 'impEurT', raw.impEurT, ...
        'impEurContract', raw.impEurContract, 'impTicks', raw.impTicks, ...
        'seEur2', raw.seEur2, 'impEurLo', raw.impEurLo, 'impEurHi', raw.impEurHi);
    end
  end
end

%% OIS (räntekurvan, ekv 20), kräver par.looOis = true vid skapandet av results.mat/results_disc.mat
if isfield(data, 'ois')
  haveOis = [~all(isnan(spline.errOis(:))), ...
             ~all(isnan(mth(1).res.errOis(:))), ...
             ~all(isnan(mth(2).res.errOis(:)))];
  if haveOis(1)
    Tois = cellfun(@tenorYears, data.ois.tenor);      % 1 x nO, konstant löptid per kolumn
    fprintf('\n=== Diebold-Mariano: OIS leave-one-out ===\n');
    dmOis = struct();
    for m = 1:numel(mth)
      if ~haveOis(m+1)
        fprintf('\n--- spline mot %s: hoppas över (errOis saknas, kör med par.looOis = true) ---\n', mth(m).name);
        continue;
      end
      % Gemensam mask: alla tre metoderna tillsammans om båda
      % referensmetoderna har errOis (som för futures), annars bara
      % spline och den här referensmetoden.
      % Dagar där steg 1 inte löstes tas bort för alla tre metoderna i
      % båda fallen (som för futures).
      if all(haveOis)
        okOis = dmMask({spline.errOis, mth(1).res.errOis, mth(2).res.errOis}, curves);
      else
        okOis = dmMask({spline.errOis, mth(m).res.errOis}, curves);
      end
      errSplineOis = spline.errOis; errSplineOis(~okOis) = NaN;
      errRefOis = mth(m).res.errOis; errRefOis(~okOis) = NaN;

      fprintf('\n--- spline mot %s ---\n', mth(m).name);
      for per = periods'
        fprintf('%s (%s):\n', per{1}, periodStr(data.dates(per{2})));
        [tab, d, raw] = dmTable(errSplineOis(per{2}, :), errRefOis(per{2}, :), Tois, par.dmBands, labels);
        disp(tab);
        if strcmp(per{1}, 'test')                   % underlag till plotDM (oavrundat), se nedan
          dmOis.(mth(m).name) = struct('d', d(:, end), 'band', raw.band, 'DM', raw.DM, ...
            'alpha', raw.alpha, 'p', raw.p, 'days', raw.days, 'lag', raw.lag);
        end
      end
    end
  else
    fprintf('\nOIS-delen hoppas över: errOis saknas för splinen (kör runModel med par.looOis = true).\n');
  end
end

%% Spara underlag för plotDM: d_t (band "alla") och DM-resultatet per band
% och för "alla", på testperioden. OIS sparas bara om den beräknades ovan
% (errOis kan saknas för splinen eller för den diskretiserade metoden).
dates = data.dates(test);
bandEdges = par.dmBands;
fut = dmFut;
if exist('dmOis', 'var') && ~isempty(fieldnames(dmOis))
  ois = dmOis; %#ok<NASGU>
  save(fullfile(par.resultsDir, 'dm.mat'), 'dates', 'bandEdges', 'fut', 'ois');
else
  save(fullfile(par.resultsDir, 'dm.mat'), 'dates', 'bandEdges', 'fut');
end
fprintf('\nSparat: %s\n', fullfile(par.resultsDir, 'dm.mat'));

function s = periodStr(d)
% En rad som "2025-01-02 - 2026-12-01" för rubriken, "inga dagar" om tomt
if isempty(d), s = 'inga dagar'; return; end
s = sprintf('%s - %s', string(d(1), 'yyyy-MM-dd'), string(d(end), 'yyyy-MM-dd'));
end

function y = tenorYears(ric)
% Nominell löptid [år] ur en OIS-RIC, t.ex. 'EUREST5Y=' -> 5, 'EUREST18M=' -> 1.5
% (samma tolkning av löptidskoden och samma ACT/365-vecka som plotMethods, fig11)
tok = regexp(ric, '(\d+)([WMY])', 'tokens', 'once');
n = str2double(tok{1});
switch tok{2}
  case 'W', y = n*7/365;
  case 'M', y = n/12;
  case 'Y', y = n;
end
end

function [tab, d, raw] = dmTable(errA, errB, T, bandEdges, labels, eur)
% DMTABLE days (dagar i DM-testet), nObs, RMSE [bp] för båda metoderna och
% Diebold-Mariano-test (DM, alpha, p, lag), en rad per löptidsband
% (bandEdges) samt en rad "alla" (alla kontrakt/löptider, oavsett band).
% alpha = P(spline bättre än referensmetoden), se dieboldMariano.
% d (dagar x band, sista kolumnen "alla") är den dagliga förlustdifferensen,
% till plotDM. raw är samma band/days/DM/alpha/p/lag som tab, men
% oavrundat (tab avrundas bara för utskriften), till dm.mat.
% eur (valfri, bara futures): struct med errA, errB (felen i €/t),
% contractSize och tick [€/t]. Ger kolumnerna dBar_eur2 (d̄ i €²/t²),
% imp_eur_t (dmImprovement, €/t), imp_eur_contract och imp_ticks. raw får
% dessutom seEur2 (Newey-West-standardfel för d̄ i €²/t²) och impEurLo,
% impEurHi (95 %-intervallet för d̄ omräknat till €/t), till plotDM.
d = [dmLossDiff(errA, errB, T, bandEdges), dmLossDiff(errA, errB, T, [0 inf])];
nB = size(d, 2);
rows = [labels(:); {'alla'}];
daysV = zeros(nB, 1); nObs = zeros(nB, 1); rmseA = nan(nB, 1); rmseB = nan(nB, 1);
DM = nan(nB, 1); alphaV = nan(nB, 1); pVal = nan(nB, 1); lagV = nan(nB, 1);
for b = 1:nB
  if b < nB
    in = T >= bandEdges(b) & T < bandEdges(b+1);
  else
    in = true(size(errA));
  end
  ok = in & ~isnan(errA) & ~isnan(errB);
  nObs(b) = nnz(ok);
  rmseA(b) = 1e4*sqrt(mean(errA(ok).^2));
  rmseB(b) = 1e4*sqrt(mean(errB(ok).^2));
  s = dieboldMariano(d(:, b));
  daysV(b) = s.n; DM(b) = s.DM; alphaV(b) = s.alpha; pVal(b) = s.p; lagV(b) = s.lag;
end
tab = table(string(rows), daysV, nObs, round(rmseA, 1), round(rmseB, 1), round(DM, 2), ...
  round(alphaV, 3), round(pVal, 3), lagV, 'VariableNames', ...
  {'band', 'days', 'nObs', 'RMSE_spline_bp', 'RMSE_ref_bp', 'DM', 'alpha', 'p', 'lag'});
raw = struct('band', string(rows), 'days', daysV, 'DM', DM, 'alpha', alphaV, 'p', pVal, 'lag', lagV);
if nargin < 6, return; end

% Euromåttet: d_t i €²/t² per band och "alla", d̄ över samma dagar som DM
% (dieboldMariano tar bort NaN-dagar), omräknat till förbättring i €/t
dEur = [dmLossDiff(eur.errA, eur.errB, T, bandEdges), dmLossDiff(eur.errA, eur.errB, T, [0 inf])];
dBarEur2 = nan(nB, 1); seEur2 = nan(nB, 1);
for b = 1:nB
  sE = dieboldMariano(dEur(:, b));
  dBarEur2(b) = sE.dBar; seEur2(b) = sE.se;          % se: Newey-West, som för DM
end
impEurT = dmImprovement(dBarEur2);
% 95 %-intervall för d̄ i €²/t², räknat om till €/t med dmImprovement
% (monoton, så ändpunkterna avbildas på ändpunkterna)
impEurLo = dmImprovement(dBarEur2 - 1.96*seEur2);
impEurHi = dmImprovement(dBarEur2 + 1.96*seEur2);
impEurContract = impEurT * eur.contractSize;
impTicks = impEurT / eur.tick;
tab = [tab, table(round(dBarEur2, 4), round(impEurT, 3), round(impEurContract, 1), round(impTicks, 1), ...
  'VariableNames', {'dBar_eur2', 'imp_eur_t', 'imp_eur_contract', 'imp_ticks'})];
raw.dBarEur2 = dBarEur2; raw.impEurT = impEurT;
raw.impEurContract = impEurContract; raw.impTicks = impTicks;
raw.seEur2 = seEur2; raw.impEurLo = impEurLo; raw.impEurHi = impEurHi;
end
