%% main.m - Terminsstruktur för EUA (parametrisk kubisk spline)
% Grundimplementation. Körs från repots rotmapp.
%
% Flöde (se rapporten, kap. 4):
%   1. Läs in data (Excel -> data/eua.mat första gången)
%   2. För varje handelsdag:
%        steg 1: räntekurvan f_r ur OIS              -> R(T)
%        steg 2: convenience yield f_q ur futures, givet R(T)
%        leave-one-out-prissättningsfel för futures (och OIS om valt)
%   3. Sammanfattning och figurer

clearvars -except data; clc;   % behåll data så att den bara läses in en gång
addpath('src');

%% 1. Inställningar
par.dataFile  = fullfile('data', 'EUA_Market_Data.xlsx');
par.oisFile   = fullfile('data', 'ois.xlsx');  % €STR-OIS, '' = ingen (R = 0)
par.oisField  = 'MID';                         % fältnamn i OIS-blocken
par.cacheFile = fullfile('data', 'eua.mat');   % ta bort filen för att läsa om Excel
par.amplPath  = getenv('AMPL_PATH');           % sätt i startup.m: setenv('AMPL_PATH', 'C:\...\AMPL')
par.trainEnd  = datetime(2024, 12, 31);        % träning t.o.m., test därefter

% Rensning av data
par.minT       = 1/12;     % utesluter futures med mindre än en månad till förfall

% Steg 1: räntekurva (OIS)
par.lambdaR    = 1e6;      % lambda_1, väljs senare med leave-one-out
par.oisBands   = [1 5];    % gränser för löptidsband [år] för trappstegsvikter
par.oisWeights = [1 1 1];  % relativ vikt W per band (<1 år, 1-5 år, >5 år)
par.gR         = [];       % vikt på f''^2, t.ex. @(tau) exp(-max(2 - tau, 0))
par.looOis     = false;    % leave-one-out för OIS (långsamt, ett AMPL-anrop per OIS)

% Steg 2: convenience yield (futures)
par.lambdaQ    = 1e4;      % lambda_2, väljs senare med leave-one-out
par.lambdaS    = 1e2;      % vikt på spotfelet z_S
par.gQ         = [];       % vikt på f''^2

%% 2. Läs in data
if ~exist('data', 'var')
  if isfile(par.cacheFile)
    load(par.cacheFile, 'data');
  else
    if ~isfile(par.oisFile), par.oisFile = ''; end
    data = loadData(par.dataFile, par.oisFile, par.oisField);
    save(par.cacheFile, 'data');
  end
end
K     = numel(data.dates);
nFut  = numel(data.fut.ric);
hasOis = isfield(data, 'ois');
if ~hasOis
  warning('main:ois', 'Ingen OIS-data: R(T) = 0, bara för att prova steg 2.');
else
  ampl = amplInit(par.amplPath);
  errOis = nan(K, numel(data.ois.tenor));
end

%% 3. Skatta kurvorna dag för dag
curveR = cell(K, 1);       % kurvor från steg 1
zR     = cell(K, 1);       % OIS-fel
curveQ = cell(K, 1);       % kurvor från steg 2
zS     = nan(K, 1);        % spotfel
err    = nan(K, nFut);     % leave-one-out-fel i ln F, kolumner som data.fut.ric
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
  [curveQ{k}, ~, zS(k)] = fitConvYield(day.fut, day.S, Rfut, par);

  % Leave-one-out-prissättningsfel
  err(k, day.fut.idx) = looFutures(day, Rfut, par);

  if mod(k, 100) == 0, fprintf('%d/%d\n', k, K); end
end

save(fullfile('results', 'results.mat'), 'par', 'curveR', 'zR', 'curveQ', 'zS', 'err');

%% 4. Sammanfattning och figurer
test = data.dates > par.trainEnd;
for p = {'träning', ~test; 'test', test}'
  e = err(p{2}, :);
  fprintf('Leave-one-out-fel futures (ln F), %s: medel %8.5f  RMSE %8.5f\n', ...
          p{1}, mean(e(:), 'omitnan'), sqrt(mean(e(:).^2, 'omitnan')));
end

% Kurvor för sista dagen
k   = K;
day = selectDay(data, k, par);
tau = linspace(0, max(day.fut.T), 500)';
figure(1); clf; hold on;
if hasOis, plot(tau, splineEval(curveR{k}.sp, curveR{k}.xi, tau)); end
plot(tau, splineEval(curveQ{k}.sp, curveQ{k}.xi, tau));
legend([repmat({'f_r'}, hasOis), {'f_q'}]);
xlabel('Löptid [år]');
title(['Terminskurvor, ' char(data.dates(k))]);

figure(2);
plot(data.dates, zS);
title('Spotfel z_S');
