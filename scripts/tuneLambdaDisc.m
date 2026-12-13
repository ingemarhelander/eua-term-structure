%% tuneLambdaDisc.m - Val av straffvikter för den diskretiserade metoden (rapport 4.5, 4.6)
% Som tuneLambda, men för runDisc (fitRateCurveDisc, fitConvYieldDisc), så att
% referensmetoden får sina straffvikter valda på samma sätt som splinen.
% Kan köras från vilken mapp som helst. Använder var par.looStep:e dag i träningsperioden.
%   Steg 1: lambdaRDisc som ger minst RMSE för OIS-felen (ekv 20)
%   Steg 2: lambdaQDisc och spotvikten lambdaSDisc, givet lambdaRDisc, med
%           samma futuresvikter som splinen (par.futWeights), som
%           ger minst RMSE för futuresfelen i ln F (ekv 23), dvs. prisfelet
% Varje dag skattas från platt startkurva, eftersom dagarna inte ligger i följd.
% parfor över dagarna: varje arbetare har en egen AMPL-arbetsmapp (amplInit
% använder process-id), via parallel.pool.Constant.
% För in de valda värdena i config/config.m (par.lambdaRDisc osv.). Ligger optimum på kanten
% av rutnätet: utvidga rutnätet (par.gridR, gridQ, gridS) och kör igen.

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end
days = find(data.dates <= par.trainEnd);
days = days(1:par.looStep:end)';
nD = numel(days); gridR = par.gridR; gridQ = par.gridQ; gridS = par.gridS;
nR = numel(gridR); nQ = numel(gridQ); nS = numel(gridS);
fprintf('%d träningsdagar\n', nD);
if isempty(gcp('nocreate')), parpool; end
amplC = parallel.pool.Constant(@() discAmplInit(par.amplPath));   % en per arbetare
rmse = @(e) sqrt(mean(e.^2, 1, 'omitnan'));

%% Steg 1: lambda_1
tic;
eR = cell(nD, 1);
parfor n = 1:nD
  day = selectDay(data, days(n), par);
  en = nan(numel(day.ois.K), nR);
  for i = 1:nR
    p = par; p.lambdaRDisc = gridR(i);
    en(:, i) = looOisDisc(day.ois, p, amplC.Value);
  end
  eR{n} = en;
end
rmseR = rmse(cell2mat(eR));
for i = 1:nR, fprintf('lambda_1 = %8.2g   RMSE %6.3f bp\n', gridR(i), 1e4*rmseR(i)); end
fprintf('Steg 1 klart på %.0f s\n', toc);
[~, iR] = min(rmseR);
lambdaR = gridR(iR);

%% Steg 2: lambda_2 och lambdaS, givet lambda_1
tic;
p1 = par; p1.lambdaRDisc = lambdaR;
eQ = cell(nD, 1);
parfor n = 1:nD
  day = selectDay(data, days(n), p1);
  curve = fitRateCurveDisc(day.ois, p1, [], amplC.Value);
  Rfut = discIntegral(curve, day.fut.T);
  en = nan(numel(day.fut.T), nQ*nS);
  for c = 1:nQ*nS
    [i, j] = ind2sub([nQ, nS], c);
    p = p1; p.lambdaQDisc = gridQ(i); p.lambdaSDisc = gridS(j);
    en(:, c) = looFuturesDisc(day, Rfut, p);
  end
  eQ{n} = en;
end
rmseQ = reshape(rmse(cell2mat(eQ)), nQ, nS);
fprintf('Steg 2 klart på %.0f s\n', toc);
[~, ij] = min(rmseQ(:));
[iQ, iS] = ind2sub(size(rmseQ), ij);
lambdaQ = par.gridQ(iQ);
lambdaS = par.gridS(iS);

%% Resultat
fprintf('\nValda värden (diskretiserad):\n  lambdaRDisc = %.3g   (RMSE OIS %.3f bp)\n', lambdaR, 1e4*rmseR(iR));
fprintf('  lambdaQDisc = %.3g, lambdaSDisc = %.3g   (RMSE futures %.3f bp ln F)\n', ...
        lambdaQ, lambdaS, 1e4*rmseQ(iQ, iS));
if any([iR == 1, iR == numel(par.gridR), iQ == 1, iQ == numel(par.gridQ), ...
        iS == 1, iS == numel(par.gridS)])
  warning('tuneLambdaDisc:edge', 'Optimum på kanten av rutnätet, utvidga rutnätet.');
end
save(fullfile(par.resultsDir, 'lambda_disc.mat'), 'par', 'days', 'rmseR', 'rmseQ', ...
     'lambdaR', 'lambdaQ', 'lambdaS');

figure(1); clf;
subplot(1, 2, 1);
semilogx(par.gridR, 1e4*rmseR, 'o-'); grid on;
xlabel('\lambda_1'); ylabel('RMSE [bp]'); title('Steg 1: leave-one-out OIS (diskretiserad)');
subplot(1, 2, 2);
semilogx(par.gridQ, 1e4*rmseQ(:, iS), 'o-'); grid on;
xlabel('\lambda_2'); ylabel('RMSE [bp ln F]');
title(sprintf('Steg 2: leave-one-out futures (\\lambda_S = %.0e)', lambdaS));
