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
par.lambdaR    = 10^3.8;   % lambda_1, vald med tuneWeightsOis med gR = LSExp (LOO-RMSE OIS
                           % 1,385 bp träning, platt för 10^3,6-10^4,2; 1e5 gav 1,473 bp)
par.oisBands   = [1 5];    % gränser för löptidsband [år] för trappstegsvikter
par.oisWeights = [1 1 1];  % relativ vikt W per band (<1 år, 1-5 år, >5 år); bandvikter gav
                           % 1,383 mot 1,387 bp på träning och sämre på test, så lika vikter
par.gR         = @(tau) 4.^min(tau - 2, 0);   % vikt på f''^2, LSExp (Blomvall 2017):
                           % exp((tau - 730)/365 * ln 4) för tau <= 730 dagar, annars 1.
                           % tuneGR: alla LSExp-former slår konstant g (1,405 bp träning,
                           % 0,905 test); bland LSExp-formerna ingen signifikant skillnad
                           % (bästa Tb=5 c=16 på kanten, DM mot denna p = 0,50), så litteraturens form
par.looOis     = false;    % leave-one-out för OIS i runModel (långsamt)

% Referensmetod: diskretiserad kurva (Blomvall 2017, lab 5), samma viktning som splinen:
% oisWeights och gR i steg 1, futWeights och gQ i steg 2. Egna lambda (tuneLambdaDisc).
par.lambdaRDisc = 10^3.75; % vald med tuneLambdaDisc med gR = LSExp (LOO-RMSE OIS 1,378 bp,
                           % platt för 10^3,5-10^4,25; splinen fick 10^3,8)
par.lambdaQDisc = 10^2.5;  % vald med tuneLambdaDisc med futWeights, kriterium ln F
                           % (LOO-RMSE 14,56 bp, var 10:e träningsdag; samma som splinen)
par.lambdaSDisc = 1e6;     % platt för lambdaSDisc >= 1e5 (spotpriset i praktiken exakt), som splinen

% Steg 2: convenience yield (futures)
% Vikter på futuresfelen, valda med tuneDecember på valperioden (kriterium
% LOO-RMSE ln F): w_j = T_j^b * (1 för decemberkontrakt, annars wND), b = 1,
% wND = 0,5, normeras per dag (futWeights). Valperioden 14,55 bp, utvärdering
% 8,00 bp mot 8,42 med lika vikter (DM -2,88, p = 0,004). [] = lika vikter i yield.
par.futWeights = @(fut) fut.T(:) .* (fut.isDec(:) + 0.5*~fut.isDec(:));
par.lambdaQ    = 10^2.5;   % lambda_2, vald med tuneDecember för vikterna ovan (kriterium ln F)
par.lambdaS    = 1e6;      % vikt på spotfelet z_S: platt för lambdaS >= 1e5 (tuneDecember)
par.gQ         = [];       % vikt på f''^2: konstant, viktad krökning bara i steg 1 (gR)
par.knotsQ     = 'futures';  % knutar för f_q: 'futures' (en per kontrakt) eller 'ois' (samma som f_r)

% Utvärdering: Diebold-Mariano (runDM, rapport ekv 24)
par.dmBands    = [0 0.5 1 2 3 5 8];    % löptidsband [år], samma som fig10 (futures) och fig13 (OIS) i plotMethods
par.contractSize = 1000;   % utsläppsrätter per ICE EUA-futures (1 lot = 1 000 EUA, tick 0,01 €/t
                           % = 10 €/lot enligt ICE:s produktspecifikation), till euromåttet i runDM

% Val av straffvikter (tuneLambda, rapport 4.5)
par.looStep    = 10;       % var looStep:e träningsdag används (looOis är långsam)
par.gridR = 10.^(2:0.25:6);
par.gridQ = 10.^(0:0.25:5);
par.gridS = 10.^(2:8);

% Val av lambdaR och bandvikter oisWeights (tuneWeightsOis, leave-one-out på OIS)
par.gridWR     = 10.^(3:0.1:5);          % lambdaR (med gR = LSExp ligger optimum kring 10^4)
par.gridW      = 10.^(-1.5:0.25:1.5);    % w för alla band utom det sista (som är 1)

% Val av formen på gR (tuneGR, leave-one-out på OIS), formerna står i skriptet
par.gridGR     = 10.^(1:0.1:7);          % lambdaR, brett eftersom formen ändrar nivån

% Släta viktprofiler för OIS (tuneWeightProfiles), profilerna står i skriptet
par.gridPR     = 10.^(3:0.25:8);         % lambdaR
par.looStepP   = 5;                      % var looStepP:e träningsdag (ca 20 min med 14 kärnor)

% Val av lambdaQ, lambdaS och vikter för futures (tuneWeightsFut), profilerna står i skriptet
par.gridFQ     = 10.^(0:0.25:6);         % lambdaQ
par.gridFS     = 10.^(0:6);              % lambdaS
par.looStepF   = 5;                      % var looStepF:e träningsdag
end
