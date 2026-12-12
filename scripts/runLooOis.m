%% runLooOis.m - Leave-one-out för OIS: räntekurvan mot OIS-räntorna (rapport 4.6, ekv 20)
% runModel och runDisc räknar OIS-felen bara med par.looOis = true, och då
% seriellt (ca 25 s per dag och metod med AMPL, alltså flera timmar). Det här
% skriptet räknar samma fel parallellt över dagarna:
%   splinen:        looOis      (platt startkurva, som i runModel)
%   diskretiserad:  looOisDisc  (dagens hela kurva som start, som i runDisc)
% och lägger in dem som errOis i results.mat och results_disc.mat, så att
% runDM (OIS-delen), plotMethods (fig13) och exportResults får underlaget.
% Bootstrap räknar alltid OIS-felen i runBootstrap.
%
% Välj dagar och metod med variablerna period och only före körningen (som
% method i plotResults), båda gäller bara en körning:
%   runLooOis                     båda metoderna, alla dagar (ca 5-10 min per metod med 14
%                                 kärnor och AMPL på lokal disk; mångdubbelt längre från nätverksdisk)
%   period = 'test'; runLooOis    bara testperioden (ca 1/3 av tiden)
%   only = 'spline'; runLooOis    bara splinen (eller only = 'disc')
% Rader för andra dagar behålls, så test och träning kan köras var för sig.
% Kör runModel och runDisc först. Kör om skriptet efter en ny körning av
% dem, eftersom de skriver över errOis. Kan köras från vilken mapp som helst.

clearvars -except data period only; clc;
if ~exist('period', 'var'), period = 'all'; end
if ~exist('only', 'var'), only = ''; end
per = period; sel = only; clear period only;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end
if ~isfield(data, 'ois')
  error('runLooOis:ois', 'Ingen OIS-data. Räntekurvan kräver data/ois.xlsx.');
end

switch per
  case 'all',  days = 1:numel(data.dates);
  case 'test', days = find(data.dates > par.trainEnd)';
  otherwise,   error('runLooOis:period', 'Okänd period "%s", välj all eller test.', per);
end
nD = numel(days);
fprintf('Leave-one-out för OIS, %d dagar (%s)\n', nD, per);

if isempty(gcp('nocreate')), parpool; end
amplS = parallel.pool.Constant(@() amplInit(par.amplPath));       % en per arbetare
amplD = parallel.pool.Constant(@() discAmplInit(par.amplPath));   % egna filer (disc.*)

mth = struct('name', {'spline', 'diskretiserad'}, 'file', {'results.mat', 'results_disc.mat'});
switch sel
  case '',       mRun = 1:2;
  case 'spline', mRun = 1;
  case 'disc',   mRun = 2;
  otherwise,     error('runLooOis:only', 'Okänd metod "%s", välj spline eller disc.', sel);
end
for m = mRun
  f = fullfile(par.resultsDir, mth(m).file);
  if ~isfile(f)
    error('runLooOis:file', '%s saknas. Kör runModel och runDisc först.', f);
  end
  vars = who('-file', f);
  if ismember('errOis', vars), S = load(f, 'errOis'); errOis = S.errOis; else, errOis = []; end
  if ~isequal(size(errOis), [numel(data.dates), numel(data.ois.tenor)])
    errOis = nan(numel(data.dates), numel(data.ois.tenor));
  end

  % Startkurva för den diskretiserade metoden: dagens kurva från runDisc
  f0 = cell(nD, 1);
  if m == 2
    S = load(f, 'curveR');
    f0 = cellfun(@(c) c.f, S.curveR(days), 'UniformOutput', false);
    clear S
  end

  q = parallel.pool.DataQueue;                 % framsteg var 100:e dag
  t0 = tic;
  progress(nD, mth(m).name);
  afterEach(q, @(~) progress(nD));
  eDay = cell(nD, 1); idxDay = cell(nD, 1); fail = false(nD, 1);
  parfor n = 1:nD
    day = selectDay(data, days(n), par);
    try
      if m == 1
        eDay{n} = looOis(day.ois, par, amplS.Value);
      else
        eDay{n} = looOisDisc(day.ois, par, amplD.Value, f0{n});
      end
    catch
      eDay{n} = nan(numel(day.ois.K), 1);      % t.ex. AMPL-fel: dagen blir NaN
      fail(n) = true;
    end
    idxDay{n} = day.ois.idx;
    send(q, n);
  end
  for n = 1:nD
    errOis(days(n), :) = NaN;
    errOis(days(n), idxDay{n}) = eDay{n};
  end
  save(f, 'errOis', '-append');
  fprintf('%s: klart på %.0f min, %d dagar med fel. Sparat errOis i %s\n', ...
          mth(m).name, toc(t0)/60, nnz(fail), f);
end

%% Sammanfattning: RMSE [bp] per period för båda metoderna och bootstrap
test = data.dates > par.trainEnd;
r = @(x) 1e4*sqrt(mean(x(:).^2, 'omitnan'));
fprintf('\nLeave-one-out-fel OIS, RMSE [bp] (egen mask per metod)\n');
for f = {'results.mat', 'results_disc.mat', 'results_boot.mat'}
  file = fullfile(par.resultsDir, f{1});
  if ~isfile(file), continue; end
  S = load(file, 'errOis');
  fprintf('  %-18s träning %5.2f   test %5.2f\n', f{1}, r(S.errOis(~test, :)), r(S.errOis(test, :)));
end

function progress(nD, name)
% Skriver ut framsteg var 100:e dag (anropas från DataQueue). Med name
% nollställs räknaren inför en ny metod.
persistent cnt t0 lbl
if nargin > 1, cnt = 0; t0 = tic; lbl = name; return; end
cnt = cnt + 1;
if mod(cnt, 100) == 0 || cnt == nD
  fprintf('  %s: %d/%d dagar (%.0f min)\n', lbl, cnt, nD, toc(t0)/60);
end
end
