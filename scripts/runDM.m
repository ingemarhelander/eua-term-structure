%% runDM.m - Diebold-Mariano-test: splinen mot referensmetoderna (rapport ekv 24-25)
% Testar om skillnaden i leave-one-out-prissättningsfel mellan splinen och
% varje referensmetod (bootstrap, diskretiserad) är signifikant, med
% Newey-West-skattade standardfel för autokorrelation mellan dagar
% (dieboldMariano). Förlustdifferensen (kvadratiskt fel) räknas per dag och
% löptidsband (dmLossDiff, par.dmBands), bara på observationer (dag,
% kontrakt) som båda metoderna har värde för (som fig10 i plotMethods).
%
% Läser results.mat, results_boot.mat och results_disc.mat: kör runModel,
% runBootstrap och runDisc först. OIS-delen (räntekurvan) kräver dessutom
% att results.mat och results_disc.mat skapades med par.looOis = true
% (bootstrap har alltid OIS-leave-one-out); saknas den hoppas den över.
% Kan köras från vilken mapp som helst.

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end

mth = struct('name', {'bootstrap', 'diskretiserad'}, 'file', {'results_boot.mat', 'results_disc.mat'});
spline = load(fullfile(par.resultsDir, 'results.mat'), 'err', 'errOis');
for m = 1:numel(mth)
  f = fullfile(par.resultsDir, mth(m).file);
  if ~isfile(f)
    error('runDM:file', '%s saknas. Kör runModel, runBootstrap och runDisc först.', f);
  end
  mth(m).res = load(f, 'err', 'errOis');
end

test = data.dates > par.trainEnd;
labels = compose('%g-%g år', par.dmBands(1:end-1)', par.dmBands(2:end)');

%% Futures (convenience yield, ekv 21-23)
Tfut = days(data.fut.expiry - data.dates) / 365;    % K x nF, minskar mot förfall
fprintf('=== Diebold-Mariano: futures leave-one-out ===\n');
for m = 1:numel(mth)
  fprintf('\n--- spline mot %s ---\n', mth(m).name);
  for per = {'test', test; 'träning', ~test}'
    fprintf('%s (%s):\n', per{1}, periodStr(data.dates(per{2})));
    disp(dmTable(spline.err(per{2}, :), mth(m).res.err(per{2}, :), Tfut(per{2}, :), par.dmBands, labels));
  end
end

%% OIS (räntekurvan, ekv 20), kräver par.looOis = true vid skapandet av results.mat/results_disc.mat
if isfield(data, 'ois')
  haveSplineOis = ~all(isnan(spline.errOis(:)));
  Tois = cellfun(@tenorYears, data.ois.tenor);      % 1 x nO, konstant löptid per kolumn
  if haveSplineOis
    fprintf('\n=== Diebold-Mariano: OIS leave-one-out ===\n');
    for m = 1:numel(mth)
      if all(isnan(mth(m).res.errOis(:)))
        fprintf('\n--- spline mot %s: hoppas över (errOis saknas, kör med par.looOis = true) ---\n', mth(m).name);
        continue;
      end
      fprintf('\n--- spline mot %s ---\n', mth(m).name);
      for per = {'test', test; 'träning', ~test}'
        fprintf('%s (%s):\n', per{1}, periodStr(data.dates(per{2})));
        disp(dmTable(spline.errOis(per{2}, :), mth(m).res.errOis(per{2}, :), Tois, par.dmBands, labels));
      end
    end
  else
    fprintf('\nOIS-delen hoppas över: errOis saknas för splinen (kör runModel med par.looOis = true).\n');
  end
end

function s = periodStr(d)
% En rad som "2025-01-02 - 2026-12-01" för rubriken, "inga dagar" om tomt
if isempty(d), s = 'inga dagar'; return; end
s = sprintf('%s - %s', string(d(1), 'yyyy-MM-dd'), string(d(end), 'yyyy-MM-dd'));
end

function y = tenorYears(ric)
% Nominell löptid [år] ur en OIS-RIC, t.ex. 'EUREST5Y=' -> 5, 'EUREST18M=' -> 1.5
% (samma tolkning av löptidskoden som oisSchedule)
tok = regexp(ric, '(\d+)([WMY])', 'tokens', 'once');
n = str2double(tok{1});
switch tok{2}
  case 'W', y = n/52;
  case 'M', y = n/12;
  case 'Y', y = n;
end
end

function tab = dmTable(errA, errB, T, bandEdges, labels)
% DMTABLE n, RMSE [bp] för båda metoderna och Diebold-Mariano-test, en rad
% per löptidsband (bandEdges) samt en rad "alla" (alla kontrakt, oavsett band).
d = [dmLossDiff(errA, errB, T, bandEdges), dmLossDiff(errA, errB, T, [0 inf])];
nB = size(d, 2);
rows = [labels(:); {'alla'}];
n = zeros(nB, 1); rmseA = nan(nB, 1); rmseB = nan(nB, 1);
DM = nan(nB, 1); pVal = nan(nB, 1); lagV = nan(nB, 1);
for b = 1:nB
  if b < nB
    in = T >= bandEdges(b) & T < bandEdges(b+1);
  else
    in = true(size(errA));
  end
  ok = in & ~isnan(errA) & ~isnan(errB);
  n(b) = nnz(ok);
  rmseA(b) = 1e4*sqrt(mean(errA(ok).^2));
  rmseB(b) = 1e4*sqrt(mean(errB(ok).^2));
  s = dieboldMariano(d(:, b));
  DM(b) = s.DM; pVal(b) = s.p; lagV(b) = s.lag;
end
tab = table(string(rows), n, round(rmseA, 1), round(rmseB, 1), round(DM, 2), round(pVal, 3), lagV, ...
  'VariableNames', {'band', 'n', 'RMSE_spline_bp', 'RMSE_ref_bp', 'DM', 'p', 'lag'});
end
