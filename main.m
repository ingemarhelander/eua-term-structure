%% main.m - Terminsstruktur för EUA (parametrisk kubisk spline)
% Grundimplementation. Körs från repots rotmapp.
%
% Flöde (se rapporten, kap. 4):
%   1. Läs in data från Excel (export från Refinitiv)
%   2. För varje handelsdag:
%        steg 1: räntekurvan f_r ur OIS              -> R(T)
%        steg 2: convenience yield f_q ur futures, givet R(T)
%        leave-one-out-prissättningsfel för futures
%   3. Sammanfattning och figurer

clearvars -except data; clc;   % behåll data så att Excel bara läses in en gång
addpath('src');

%% 1. Inställningar
par.dataFile   = fullfile('data', 'eua.xlsx');
par.amplPath   = "C:\Users\...\AMPL";     % TODO: egen sökväg till AMPL-mappen

% Rensning av data
par.minT       = 1/12;     % utesluter futures med mindre än en månad till förfall

% Steg 1: räntekurva (OIS)
par.lambdaR    = 1e4;      % total vikt på OIS-fel (sätts för hand tills vidare)
par.oisBands   = [1 5];    % gränser för löptidsband [år] för trappstegsvikter
par.oisWeights = [1 1 1];  % relativ vikt W per band (<1 år, 1-5 år, >5 år)
par.gR         = [];       % valfri vikt på f'' per knutintervall ([] = 1)

% Steg 2: convenience yield (futures)
par.lambdaQ    = 1e2;      % vikt på futuresfel (sätts för hand tills vidare)
par.lambdaS    = 1e2;      % vikt på spotfelet z_S (sätts för hand tills vidare)
par.gQ         = [];       % valfri vikt på f'' per knutintervall

%% 2. Läs in data
if ~exist('data', 'var')                  % läs bara in en gång
  data = loadData(par.dataFile);
end
K     = numel(data.dates);
nFall = numel(data.fut.ric);

%% 3. Skatta kurvorna dag för dag
ampl = amplInit(par.amplPath, fullfile('src', 'rateSpline.mod'));

curveR = cell(K, 1);       % kurvor från steg 1
zR     = cell(K, 1);       % OIS-fel
curveQ = cell(K, 1);       % kurvor från steg 2
zS     = nan(K, 1);        % spotfel
err    = nan(K, nFall);    % leave-one-out-fel i ln F, kolumner som data.fut.ric
xi0    = [];

for k = 1:K
  day = selectDay(data, k, par);

  % Steg 1: räntekurva (föregående dags lösning som startvärde)
  [curveR{k}, zR{k}] = fitRateCurve(day.ois, par, xi0, ampl);
  xi0 = curveR{k}.xi;

  % R(T) vid futures förfall
  Rfut = splineIntegral(curveR{k}.sp, day.fut.T) * curveR{k}.xi;

  % Steg 2: convenience yield skattad på alla kontrakt
  [curveQ{k}, ~, zS(k)] = fitConvYield(day.fut, day.S, Rfut, par);

  % Leave-one-out-prissättningsfel
  err(k, day.fut.idx) = looFutures(day, Rfut, par);
end

ampl.close();
clear ampl;

save(fullfile('results', 'results.mat'), 'par', 'curveR', 'zR', 'curveQ', ...
     'zS', 'err');

%% 4. Sammanfattning och figurer
fprintf('Leave-one-out-fel för futures (ln F):\n');
fprintf('  medel %8.5f   RMSE %8.5f\n', mean(err(:), 'omitnan'), ...
        sqrt(mean(err(:).^2, 'omitnan')));

% Kurvor för sista dagen (TODO: välj intressanta dagar)
k   = K;
day = selectDay(data, k, par);
tau = linspace(0, max(day.fut.T), 500)';
figure(1);
plot(tau, splineEval(curveR{k}.sp, curveR{k}.xi, tau), ...
     tau, splineEval(curveQ{k}.sp, curveQ{k}.xi, tau));
legend('f_r', 'f_q');
xlabel('Löptid [år]');
title(['Terminskurvor, ' datestr(data.dates(k))]);

figure(2);
plot(data.dates, zS);
datetick('x');
title('Spotfel z_S');
