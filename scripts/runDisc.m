%% runDisc.m - Referensmetod: diskretiserad kurva (Blomvall 2017, rapport 4.6)
% Samma två steg, straff och leave-one-out som runModel, men med en
% terminsränta per dag i stället för en kubisk spline (lab 5:s modell med
% splinens villkor):
%   steg 1: f_r per dag ur OIS, AMPL + IPOPT        (fitRateCurveDisc)
%   steg 2: f_q per dag ur futures, glest KKT-system (fitConvYieldDisc)
% Straffvikter: par.lambdaRDisc, lambdaQDisc, lambdaSDisc (config).
% Kan köras från vilken mapp som helst (ca 10 min, mer med par.looOis).
% Resultat: results/results_disc.mat med samma variabler som results.mat.

clearvars -except data; clc;   % behåll data så att den bara läses in en gång
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end
if ~isfield(data, 'ois')
  error('runDisc:ois', 'Ingen OIS-data. Räntekurvan kräver data/ois.xlsx.');
end
ampl = discAmplInit(par.amplPath);

K      = numel(data.dates);
curveR = cell(K, 1);                       % kurvor från steg 1
zR     = cell(K, 1);                       % OIS-fel
curveQ = cell(K, 1);                       % kurvor från steg 2
zS     = nan(K, 1);                        % spotfel
err    = nan(K, numel(data.fut.ric));      % leave-one-out-fel i ln F, kolumner som data.fut.ric
errOis = nan(K, numel(data.ois.tenor));    % leave-one-out-fel OIS (om par.looOis)
f0     = [];

for k = 1:K
  day = selectDay(data, k, par);

  % Steg 1: räntekurva (föregående dags lösning som startvärde)
  [curveR{k}, zR{k}] = fitRateCurveDisc(day.ois, par, f0, ampl);
  f0 = curveR{k}.f;
  Rfut = discIntegral(curveR{k}, day.fut.T);
  if par.looOis
    errOis(k, day.ois.idx) = looOisDisc(day.ois, par, ampl, f0);
  end

  % Steg 2: convenience yield skattad på alla kontrakt
  [curveQ{k}, ~, zS(k)] = fitConvYieldDisc(day.fut, day.S, Rfut, par);

  % Leave-one-out-prissättningsfel
  err(k, day.fut.idx) = looFuturesDisc(day, Rfut, par);

  if mod(k, 100) == 0, fprintf('%d/%d\n', k, K); end
end

save(fullfile(par.resultsDir, 'results_disc.mat'), 'par', 'curveR', 'zR', 'curveQ', 'zS', 'err', 'errOis');

%% Sammanfattning (samma tabell som runModel)
fprintf('IPOPT: %d av %d dagar ej "solved"\n', sum(~cellfun(@(c) c.solved, curveR)), K);
test = data.dates > par.trainEnd;
dec = month(data.fut.expiry) == 12;        % decemberkontrakt (mest likvida)
r = @(x) 1e4*sqrt(mean(x(:).^2, 'omitnan'));
fprintf('Leave-one-out-fel futures, RMSE i ln F [bp]\n');
fprintf('  %-8s %6s %6s %7s\n', '', 'alla', 'dec', 'övriga');
for p = {'träning', ~test; 'test', test}'
  e = err(p{2}, :);
  fprintf('  %-8s %6.1f %6.1f %7.1f\n', p{1}, r(e), r(e(:, dec)), r(e(:, ~dec)));
end
if par.looOis
  fprintf('Leave-one-out-fel OIS, RMSE [bp]: träning %.2f, test %.2f\n', ...
          r(errOis(~test, :)), r(errOis(test, :)));
end
