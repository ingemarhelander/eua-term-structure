%% tuneLambdaDisc.m - Val av straffvikter för den diskretiserade metoden (rapport 4.5, 4.6)
% Som tuneLambda, men för runDisc (fitRateCurveDisc, fitConvYieldDisc), så att
% referensmetoden får sina straffvikter valda på samma sätt som splinen.
% Kan köras från vilken mapp som helst. Använder var par.looStep:e dag i träningsperioden.
%   Steg 1: lambdaRDisc som ger minst RMSE för OIS-felen (ekv 20)
%   Steg 2: lambdaQDisc och spotvikten lambdaSDisc, givet lambdaRDisc, som
%           ger minst RMSE för futuresfelen i yield-enheter, e/T (ekv 21)
% Varje dag skattas från platt startkurva, eftersom dagarna inte ligger i följd.
% För in de valda värdena i config/config.m (par.lambdaRDisc osv.). Ligger optimum på kanten
% av rutnätet: utvidga rutnätet (par.gridR, gridQ, gridS) och kör igen.

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end
ampl = discAmplInit(par.amplPath);
days = find(data.dates <= par.trainEnd);
days = days(1:par.looStep:end)';
fprintf('%d träningsdagar\n', numel(days));

%% Steg 1: lambda_1
rmseR = nan(size(par.gridR));
for i = 1:numel(par.gridR)
  p = par;
  p.lambdaRDisc = par.gridR(i);
  e = [];
  for k = days
    day = selectDay(data, k, p);
    e = [e; looOisDisc(day.ois, p, ampl)]; %#ok<AGROW>
  end
  rmseR(i) = sqrt(mean(e.^2, 'omitnan'));
  fprintf('lambda_1 = %8.0e   RMSE %6.2f bp\n', par.gridR(i), 1e4*rmseR(i));
end
[~, iR] = min(rmseR);
lambdaR = par.gridR(iR);

%% Steg 2: lambda_2 och lambdaS, givet lambda_1
p = par;
p.lambdaRDisc = lambdaR;
dayData = cell(numel(days), 1);            % dag och R(T_j), skattas en gång
for n = 1:numel(days)
  day = selectDay(data, days(n), p);
  curve = fitRateCurveDisc(day.ois, p, [], ampl);
  dayData{n} = {day, discIntegral(curve, day.fut.T)};
end

rmseQ = nan(numel(par.gridQ), numel(par.gridS));
for i = 1:numel(par.gridQ)
  for j = 1:numel(par.gridS)
    p.lambdaQDisc = par.gridQ(i);
    p.lambdaSDisc = par.gridS(j);
    e = [];
    for n = 1:numel(days)
      [day, Rfut] = dayData{n}{:};
      e = [e; looFuturesDisc(day, Rfut, p) ./ day.fut.T]; %#ok<AGROW>
    end
    rmseQ(i, j) = sqrt(mean(e.^2, 'omitnan'));
  end
end
[~, ij] = min(rmseQ(:));
[iQ, iS] = ind2sub(size(rmseQ), ij);
lambdaQ = par.gridQ(iQ);
lambdaS = par.gridS(iS);

%% Resultat
fprintf('\nValda värden (diskretiserad):\n  lambdaRDisc = %.0e   (RMSE OIS %.2f bp)\n', lambdaR, 1e4*rmseR(iR));
fprintf('  lambdaQDisc = %.0e, lambdaSDisc = %.0e   (RMSE futures %.2f bp yield)\n', ...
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
xlabel('\lambda_2'); ylabel('RMSE [bp yield]');
title(sprintf('Steg 2: leave-one-out futures (\\lambda_S = %.0e)', lambdaS));
