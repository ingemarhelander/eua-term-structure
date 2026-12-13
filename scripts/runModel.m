%% runModel.m - Terminsstruktur för EUA (parametrisk kubisk spline)
% Grundimplementation. Kan köras från vilken mapp som helst.
%
% Flöde (se rapporten, kap. 4):
%   1. Läs in data (Excel -> data/eua.mat första gången)
%   2. För varje handelsdag:
%        steg 1: räntekurvan f_r ur OIS              -> R(T)
%        steg 2: convenience yield f_q ur futures, givet R(T)
%        leave-one-out-prissättningsfel för futures (och OIS om valt)
%   3. Sammanfattning. Figurer: plotting/plotResults.m
% Inställningar och straffvikter: config/config.m (välj lambda med scripts/tuneLambda.m)

clearvars -except data; clc;   % behåll data så att den bara läses in en gång
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end

K      = numel(data.dates);
hasOis = isfield(data, 'ois');
if hasOis
  ampl = amplInit(par.amplPath);
else
  warning('runModel:ois', 'Ingen OIS-data: R(T) = 0, bara för att prova steg 2.');
end

%% Skatta kurvorna dag för dag
curveR = cell(K, 1);                       % kurvor från steg 1
zR     = cell(K, 1);                       % OIS-fel
curveQ = cell(K, 1);                       % kurvor från steg 2
zS     = nan(K, 1);                        % spotfel
err    = nan(K, numel(data.fut.ric));      % leave-one-out-fel i ln F, kolumner som data.fut.ric
errOis = [];                               % leave-one-out-fel OIS (om par.looOis)
if hasOis, errOis = nan(K, numel(data.ois.tenor)); end
xi0    = [];

for k = 1:K
  day = selectDay(data, k, par);

  if hasOis
    % Steg 1: räntekurva (föregående dags lösning som startvärde)
    [curveR{k}, zR{k}] = fitRateCurve(day.ois, par, xi0, ampl);
    xi0 = curveR{k}.xi;
    Rfut = splineIntegral(curveR{k}.sp, day.fut.T) * curveR{k}.xi;
    if par.looOis
      errOis(k, day.ois.idx) = looOis(day.ois, par, ampl);
    end
  else
    Rfut = zeros(size(day.fut.T));
  end

  % Steg 2: convenience yield skattad på alla kontrakt
  [curveQ{k}, ~, zS(k)] = fitConvYield(day.fut, day.S, Rfut, par, convYieldKnots(day, par));

  % Leave-one-out-prissättningsfel
  err(k, day.fut.idx) = looFutures(day, Rfut, par);

  if mod(k, 100) == 0, fprintf('%d/%d\n', k, K); end
end

save(fullfile(par.resultsDir, 'results.mat'), 'par', 'curveR', 'zR', 'curveQ', 'zS', 'err', 'errOis');
% Kopia per knutval, så att båda varianterna kan jämföras i efterhand
copyfile(fullfile(par.resultsDir, 'results.mat'), ...
         fullfile(par.resultsDir, ['results_knots_' par.knotsQ '.mat']));

%% Sammanfattning
if hasOis
  fprintf('IPOPT: %d av %d dagar ej "solved"\n', sum(~cellfun(@(c) c.solved, curveR)), K);
end
test = data.dates > par.trainEnd;
dec = month(data.fut.expiry) == 12;        % decemberkontrakt (mest likvida)
r = @(x) 1e4*sqrt(mean(x(:).^2, 'omitnan'));
fprintf('Leave-one-out-fel futures, RMSE i ln F [bp]\n');
fprintf('  %-8s %6s %6s %7s\n', '', 'alla', 'dec', 'övriga');
for p = {'träning', ~test; 'test', test}'
  e = err(p{2}, :);
  fprintf('  %-8s %6.1f %6.1f %7.1f\n', p{1}, r(e), r(e(:, dec)), r(e(:, ~dec)));
end
