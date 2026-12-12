%% runReport.m - All utvärdering i en körning, med allt som skrivs ut sparat som text
% Underlag till rapportens resultat, diskussion och slutsats. Kör i ordning:
%   exportResults        alla tabeller i results/rapport/resultat.md och csv/
%   runDM                Diebold-Mariano per löptidsband (results/dm.mat)
%   plotDM               fig15, fig16, fig33
%   robustDM             lags, bid-ask-spreaden, inflytelserika dagar, halvår
%                        (läser BID/ASK ur Excel första gången, ett par minuter)
%   plotMethods          fig9-fig14 och felen per löptid som tabell
%   plotResults          figurerna för spline, bootstrap och diskretiserad
%   analyzeErrors        felen per år, volatilitet, nynoterade kontrakt, brytdatum
% Det som varje skript skriver i kommandofönstret sparas i
% results/rapport/logg/<steg>.txt. Ingen skattning och inget val av lambda
% görs här: kör runModel, runBootstrap, runDisc och runLooOis först (README).
% Ta bort en rad ur steps för att hoppa över ett steg. Ett steg som ger fel
% stoppar inte de andra; felet står i loggen och i sammanfattningen.
% Kan köras från vilken mapp som helst.

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end
logDir = fullfile(par.resultsDir, 'rapport', 'logg');
if ~isfolder(logDir), mkdir(logDir); end

% skript, loggens namn, method till plotResults ('' = ingen)
steps = {
  'scripts/exportResults.m', 'exportResults',      ''
  'scripts/runDM.m',         'runDM',              ''
  'plotting/plotDM.m',       'plotDM',             ''
  'scripts/robustDM.m',      'robustDM',           ''
  'plotting/plotMethods.m',  'plotMethods',        ''
  'plotting/plotResults.m',  'plotResults_spline', 'spline'
  'plotting/plotResults.m',  'plotResults_boot',   'boot'
  'plotting/plotResults.m',  'plotResults_disc',   'disc'
  'scripts/analyzeErrors.m', 'analyzeErrors',      ''};
nS = size(steps, 1);
msg = strings(nS, 1); sec = zeros(nS, 1);
for s = 1:nS
  fprintf('=== %d/%d %s ===\n', s, nS, steps{s, 2});
  t = tic;
  msg(s) = runLogged(fullfile(root, steps{s, 1}), fullfile(logDir, [steps{s, 2} '.txt']), data, steps{s, 3});
  sec(s) = toc(t);
  close all
end

summary = table(string(steps(:, 2)), round(sec), msg, 'VariableNames', {'steg', 'sekunder', 'resultat'});
disp(summary);
writetable(summary, fullfile(logDir, 'sammanfattning.csv'), 'Encoding', 'UTF-8');
fprintf('Loggar i %s, tabeller i %s\n', logDir, fullfile(par.resultsDir, 'rapport', 'resultat.md'));

function msg = runLogged(script, logFile, data, method) %#ok<INUSL> data och method används av skripten
% Kör skriptet i den här funktionens arbetsyta, så att skriptets clearvars
% inte rör runReport, och sparar det som skrivs ut i logFile. data följer
% med så att den inte läses in igen. method (plotResults) bara om den inte är tom.
if isempty(method), clear method; end
if isfile(logFile), delete(logFile); end
diary(logFile);
try
  run(script);
  msg = "ok";
catch ME
  msg = "fel: " + string(ME.message);
  fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
end
diary off
end
