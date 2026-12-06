%% runBootstrap.m - Referensmetod: bootstrap med linjär interpolering (rapport 4.6)
% Samma två steg och samma leave-one-out som runModel, men kurvorna går
% exakt genom alla priser och har inga straffvikter (Hagan & West 2006):
%   steg 1: R(t) bootstrappas ur OIS, linjär i t mellan knutarna   (bootRateCurve)
%   steg 2: Q(T_j) = R(T_j) - ln(F_j/S), linjär mellan knutarna    (bootConvYield)
% Kräver inte AMPL. Kan köras från vilken mapp som helst (ca 2-3 min).
% Resultat: results/results_boot.mat med samma variabler och format som
% results.mat från runModel (curveR, curveQ, err, errOis), men utan zR och zS.

clearvars -except data; clc;   % behåll data så att den bara läses in en gång
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end
if ~isfield(data, 'ois')
  error('runBootstrap:ois', 'Ingen OIS-data. Bootstrap av räntekurvan kräver data/ois.xlsx.');
end

K      = numel(data.dates);
curveR = cell(K, 1);                       % kurvor från steg 1
curveQ = cell(K, 1);                       % kurvor från steg 2
err    = nan(K, numel(data.fut.ric));      % leave-one-out-fel i ln F, kolumner som data.fut.ric
errOis = nan(K, numel(data.ois.tenor));    % leave-one-out-fel OIS, kolumner som data.ois.tenor

for k = 1:K
  day = selectDay(data, k, par);

  % Steg 1: räntekurva
  curveR{k} = bootRateCurve(day.ois);
  Rfut = bootIntegral(curveR{k}, day.fut.T);

  % Steg 2: convenience yield
  curveQ{k} = bootConvYield(day.fut, day.S, Rfut);

  % Leave-one-out-fel (snabbt, så OIS görs alltid)
  err(k, day.fut.idx) = looFuturesBoot(day, Rfut);
  errOis(k, day.ois.idx) = looOisBoot(day.ois);

  if mod(k, 100) == 0, fprintf('%d/%d\n', k, K); end
end

save(fullfile(par.resultsDir, 'results_boot.mat'), 'par', 'curveR', 'curveQ', 'err', 'errOis');

%% Sammanfattning (samma tabell som runModel)
fprintf('fzero: %d av %d dagar ej lösta\n', sum(~cellfun(@(c) c.solved, curveR)), K);
test = data.dates > par.trainEnd;
dec = month(data.fut.expiry) == 12;        % decemberkontrakt (mest likvida)
r = @(x) 1e4*sqrt(mean(x(:).^2, 'omitnan'));
fprintf('Leave-one-out-fel futures, RMSE i ln F [bp]\n');
fprintf('  %-8s %6s %6s %7s\n', '', 'alla', 'dec', 'övriga');
for p = {'träning', ~test; 'test', test}'
  e = err(p{2}, :);
  fprintf('  %-8s %6.1f %6.1f %7.1f\n', p{1}, r(e), r(e(:, dec)), r(e(:, ~dec)));
end
fprintf('Leave-one-out-fel OIS, RMSE [bp]: träning %.2f, test %.2f\n', ...
        r(errOis(~test, :)), r(errOis(test, :)));
