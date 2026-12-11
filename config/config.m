function par = config()
% CONFIG Alla inställningar för en körning (runModel, tuneLambda, plotResults, tester).
% Vill man prova något annat: ändra här, eller skriv över fältet i skriptet
% efter par = config(), t.ex. par.lambdaR = 1e5.

% Sökvägar (absoluta, så att skripten kan köras från vilken mapp som helst)
par.root       = fileparts(fileparts(mfilename('fullpath')));
par.dataFile   = fullfile(par.root, 'data', 'EUA_Market_Data.xlsx');
par.oisFile    = fullfile(par.root, 'data', 'ois.xlsx');  % €STR-OIS, saknas filen sätts R = 0
par.oisField   = 'MID';                                   % fältnamn i OIS-blocken
par.cacheFile  = fullfile(par.root, 'data', 'eua.mat');   % ta bort filen för att läsa om Excel
par.resultsDir = fullfile(par.root, 'results');
par.amplPath   = getenv('AMPL_PATH');                     % AMPL-mappen: miljövariabel, annars
localFile      = fullfile(par.root, 'config', 'local.txt');  % config/local.txt från scripts/setup.m
if isempty(par.amplPath) && isfile(localFile)
  par.amplPath = strtrim(fileread(localFile));
end

% Period
par.trainEnd   = datetime(2024, 12, 31);   % träning t.o.m., test därefter

% Rensning av data
par.minT       = 1/12;     % utesluter futures med mindre än en månad till förfall

% Steg 1: räntekurva (OIS)
par.lambdaR    = 1e5;      % lambda_1, vald med tuneLambda (RMSE OIS 1,41 bp)
par.oisBands   = [1 5];    % gränser för löptidsband [år] för trappstegsvikter
par.oisWeights = [1 1 1];  % relativ vikt W per band (<1 år, 1-5 år, >5 år)
par.gR         = @(tau) 4.^min(tau - 2, 0);   % vikt på f''^2, LSExp (Blomvall 2017):
                           % exp((tau - 730)/365 * ln 4) för tau <= 730 dagar, annars 1
par.looOis     = false;    % leave-one-out för OIS i runModel (långsamt)

% Referensmetod: diskretiserad kurva (Blomvall 2017, lab 5), samma OIS-vikter och gR
par.lambdaRDisc = 1e5;     % vald med tuneLambdaDisc (RMSE OIS 1,39 bp)
par.lambdaQDisc = 1e3;     % vald med tuneLambdaDisc (RMSE futures 9,78 bp yield)
par.lambdaSDisc = 1e4;     % vald med tuneLambdaDisc

% Steg 2: convenience yield (futures)
% Vikter på futuresfelen: "december wND=0.3" ur tuneWeightsFut, bäst på
% prisfelet (LOO-RMSE ln F 7,82 bp utvärdering mot 8,42 med lika vikter).
% w_j = T_j * (1 för decemberkontrakt, annars 0,3), normeras per dag (futWeights).
% [] = lika vikter i yield.
par.futWeights = @(fut) fut.T(:) .* (fut.isDec(:) + 0.3*~fut.isDec(:));
par.lambdaQ    = 10^2.25;  % lambda_2, vald med tuneWeightsFut för vikterna ovan (kriterium ln F)
par.lambdaS    = 1e6;      % vikt på spotfelet z_S, vald med tuneWeightsFut
par.gQ         = [];       % vikt på f''^2

% Utvärdering: Diebold-Mariano (runDM, rapport ekv 24)
par.dmBands    = [0 0.5 1 2 3 5 8];    % löptidsband [år], samma som fig10 (futures) och fig13 (OIS) i plotMethods
par.contractSize = 1000;   % utsläppsrätter per ICE EUA-futures (1 lot = 1 000 EUA, tick 0,01 €/t
                           % = 10 €/lot enligt ICE:s produktspecifikation), till euromåttet i runDM

% Val av straffvikter (tuneLambda, rapport 4.5)
par.looStep    = 10;       % var looStep:e träningsdag används (looOis är långsam)
par.gridR      = 10.^(3:9);
par.gridQ      = 10.^(0:8);
par.gridS      = 10.^(-2:6);

% Val av lambdaR och bandvikter oisWeights (tuneWeightsOis, leave-one-out på OIS)
par.gridWR     = 10.^(4:0.1:6);          % lambdaR
par.gridW      = 10.^(-1.5:0.25:1.5);    % w för alla band utom det sista (som är 1)

% Släta viktprofiler för OIS (tuneWeightProfiles), profilerna står i skriptet
par.gridPR     = 10.^(3:0.25:8);         % lambdaR
par.looStepP   = 5;                      % var looStepP:e träningsdag (ca 20 min med 14 kärnor)

% Val av lambdaQ, lambdaS och vikter för futures (tuneWeightsFut), profilerna står i skriptet
par.gridFQ     = 10.^(0:0.25:6);         % lambdaQ
par.gridFS     = 10.^(0:6);              % lambdaS
par.looStepF   = 5;                      % var looStepF:e träningsdag
end
