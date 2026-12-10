%% plotResults.m - Figurer från senaste körningen av scripts/runModel.m
% Kan köras från vilken mapp som helst. Sparar PNG-filer i results/.

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end
load(fullfile(par.resultsDir, 'results.mat'), 'curveR', 'curveQ', 'zR', 'zS', 'err');
hasOis = isfield(data, 'ois');
K = numel(data.dates);
pick = arrayfun(@(d) find(data.dates >= d, 1), ...       % exempeldagar
                datetime({'2021-06-01', '2022-10-03', '2024-06-03', '2026-12-01'}));
names = cellstr(string(data.dates(pick), 'yyyy-MM-dd'));

%% 1. Kurvor för exempeldagarna
fig = newFigure(1100, 420);
for p = 1:2
  subplot(1, 2, p); hold on; box on; grid on;
  for k = pick
    if p == 1, c = curveR{k}; else, c = curveQ{k}; end
    if isempty(c), continue; end
    t = linspace(0, max(c.sp.knots), 300)';
    plot(t, 100*splineEval(c.sp, c.xi, t), 'LineWidth', 1.5);
  end
  xlabel('Löptid [år]'); ylabel('%'); legend(names, 'Location', 'best');
  if p == 1, title('Räntekurva f_r'); else, title('Convenience yield f_q'); end
end
exportgraphics(fig, fullfile(par.resultsDir, 'fig1_curves.png'));

%% 2. Sista exempeldagen: marknad mot modell och leave-one-out-fel
k = pick(end);
day = selectDay(data, k, par);
Rfut = zeros(size(day.fut.T));
if hasOis, Rfut = splineIntegral(curveR{k}.sp, day.fut.T) * curveR{k}.xi; end
qbar = Rfut./day.fut.T - log(day.fut.F/day.S)./day.fut.T;   % ekv 18
qbar = qbar + zS(k)./day.fut.T;                             % spotpris korrigerat, S*exp(z_S)
t = linspace(0.01, max(day.fut.T), 300)';
qModel = (splineIntegral(curveQ{k}.sp, t) * curveQ{k}.xi) ./ t;   % Q(tau)/tau
fig = newFigure(1100, 420);
subplot(1, 2, 1); hold on; box on; grid on;
plot(t, 100*qModel, 'LineWidth', 1.5);
plot(day.fut.T, 100*qbar, 'o');
xlabel('Löptid [år]'); ylabel('%');
legend('modell: Q(\tau)/\tau', 'marknad: ekv 18 med spotpris S e^{z_S}');
title(sprintf('Implicit yield, z_S = %.1f bp', 1e4*zS(k)));
subplot(1, 2, 2); box on; grid on;
bar(day.fut.T, 1e4*err(k, day.fut.idx), 0.4);
xlabel('Löptid [år]'); ylabel('bp av ln F'); title('Leave-one-out-fel');
sgtitle(['Futures ' names{end}]);
exportgraphics(fig, fullfile(par.resultsDir, 'fig2_oneday.png'));

%% 3. Leave-one-out-fel per löptid: träning/test och december/övriga månader
T = days(data.fut.expiry - data.dates) / 365;
edges = [0 0.5 1 2 3 5 8];
test = data.dates > par.trainEnd;
dec = month(data.fut.expiry) == 12;             % decemberkontrakt (mest likvida)
groups = {~test & dec, ~test & ~dec, test & dec, test & ~dec};
rmse = nan(numel(edges) - 1, numel(groups));
for b = 1:numel(edges) - 1
  in = T >= edges(b) & T < edges(b+1);
  for g = 1:numel(groups)
    rmse(b, g) = sqrt(mean(err(in & groups{g}).^2, 'omitnan'));
  end
end
fig = newFigure(900, 420); box on; grid on;
labels = compose('%g-%g år', edges(1:end-1)', edges(2:end)');
bar(categorical(labels, labels), 1e4*rmse);
ylabel('RMSE [bp av ln F]');
legend('träning, dec', 'träning, övriga', 'test, dec', 'test, övriga', 'Location', 'northwest');
title('Leave-one-out-fel för futures per löptid');
exportgraphics(fig, fullfile(par.resultsDir, 'fig3_loo_maturity.png'));

%% 4. Över tid: spotfel, leave-one-out-RMSE och OIS-fel
fig = newFigure(1100, 650);
subplot(3, 1, 1); plot(data.dates, 1e4*zS); grid on;
ylabel('bp'); title('Spotfel z_S');
subplot(3, 1, 2); plot(data.dates, 1e4*sqrt(mean(err.^2, 2, 'omitnan'))); grid on;
ylabel('bp av ln F'); title('Leave-one-out-RMSE för futures per dag');
if hasOis
  subplot(3, 1, 3); plot(data.dates, 1e4*cellfun(@(z) max(abs(z)), zR)); grid on;
  ylabel('bp'); title('Största OIS-felet per dag (i skattningen)');
end
exportgraphics(fig, fullfile(par.resultsDir, 'fig4_time.png'));

%% 5. f_q över tid och löptid
tq = linspace(0, 4, 81)';
Fq = nan(numel(tq), K);
for k = 1:K
  ok = tq <= max(curveQ{k}.sp.knots);
  Fq(ok, k) = 100*splineEval(curveQ{k}.sp, curveQ{k}.xi, tq(ok));
end
fig = newFigure(1100, 420);
imagesc(datenum(data.dates), tq, Fq, 'AlphaData', ~isnan(Fq)); axis xy;
datetick('x', 'yyyy', 'keeplimits'); colorbar; clim([-4 1]);
ylabel('Löptid [år]'); title('Convenience yield f_q [%]');
exportgraphics(fig, fullfile(par.resultsDir, 'fig5_fq_heatmap.png'));

%% 6. Splinerna för exempeldagarna: polynombitar, knutar och anpassning
% Övre raden: splinen f(tau), en färg per polynom. Streckat: medelvärdet
% fram till tau, R(tau)/tau resp. Q(tau)/tau, som räknas ur splinen (inte data).
% Nedre raden: marknadspriser mot modellen.
col = [0 0.45 0.74; 0.85 0.33 0.1];
for n = 1:numel(pick)
  k = pick(n);
  day = selectDay(data, k, par);
  Rfut = zeros(size(day.fut.T));
  if hasOis, Rfut = splineIntegral(curveR{k}.sp, day.fut.T) * curveR{k}.xi; end
  qbar = Rfut./day.fut.T - log(day.fut.F/day.S)./day.fut.T;     % ekv 18
  fig = newFigure(1200, 800);

  for p = 1:2
    if p == 1, c = curveR{k}; else, c = curveQ{k}; end
    if isempty(c), continue; end
    subplot(2, 2, p); hold on; box on; grid on;
    for i = 1:c.sp.n                                % ett polynom per intervall
      t = linspace(c.sp.knots(i), c.sp.knots(i+1), 50)';
      h = plot(t, 100*splineEval(c.sp, c.xi, t), 'Color', col(mod(i, 2) + 1, :), 'LineWidth', 2);
      if i == 1, hPiece = h; end
    end
    hKnot = plot(c.sp.knots, 100*splineEval(c.sp, c.xi, c.sp.knots), 'k.', 'MarkerSize', 14);
    t = linspace(0.01, max(c.sp.knots), 300)';
    hMean = plot(t, 100*(splineIntegral(c.sp, t) * c.xi) ./ t, 'k--');
    xlabel('Löptid \tau [år]'); ylabel('%');
    if p == 1
      title('Räntekurva f_r(\tau), knutar vid OIS-förfall');
      legend([hPiece hKnot hMean], {'f_r(\tau), en färg per polynom', ...
             'knut (kurvans värde, inte data)', 'nollkupongränta R(\tau)/\tau (härledd)'}, ...
             'Location', 'best');
    else
      title('Convenience yield f_q(\tau), knutar vid futures förfall');
      legend([hPiece hKnot hMean], {'f_q(\tau), en färg per polynom', ...
             'knut (kurvans värde, inte data)', 'medel Q(\tau)/\tau (härlett)'}, ...
             'Location', 'best');
    end
  end

  if hasOis                                         % OIS: noterad mot modellens swapränta (ekv 15)
    subplot(2, 2, 3); hold on; box on; grid on;
    Kmod = zeros(size(day.ois.K));
    for i = 1:numel(Kmod)
      s = day.ois.sched(i);
      D = exp(-splineIntegral(curveR{k}.sp, [s.t0; s.tPay]) * curveR{k}.xi);
      Kmod(i) = (D(1) - D(end)) / sum(s.delta .* D(2:end));
    end
    plot(day.ois.T, 100*day.ois.K, 'o', day.ois.T, 100*Kmod, 'x', 'MarkerSize', 8);
    xlabel('Löptid [år]'); ylabel('%');
    legend('noterad OIS-ränta', 'swapränta ur f_r (ekv 15)', 'Location', 'best');
    title(sprintf('OIS: noterat mot modell, största fel %.2f bp', 1e4*max(abs(day.ois.K - Kmod))));
  end

  % Futures: implicit yield (ekv 18) med spotpriset korrigerat för z_S, S*exp(z_S).
  % Då ska punkterna jämföras med Q(tau)/tau, samma kurva som den streckade ovan,
  % och avståndet är felet z_j. (Med noterat S vore modellen (Q - z_S)/T.)
  subplot(2, 2, 4); hold on; box on; grid on;
  t = linspace(0.01, max(curveQ{k}.sp.knots), 300)';
  plot(t, 100*(splineIntegral(curveQ{k}.sp, t) * curveQ{k}.xi) ./ t, 'k--', 'LineWidth', 1.2);
  plot(day.fut.T, 100*(qbar + zS(k)./day.fut.T), 'o');
  xlabel('Löptid [år]'); ylabel('%');
  legend('modell: Q(\tau)/\tau (samma som streckad ovan)', ...
         'marknad: ekv 18 med spotpris S e^{z_S}', 'Location', 'best');
  title(sprintf('Futures: implicit yield, z_S = %.1f bp', 1e4*zS(k)));
  subtitle('Kurvan ska inte gå genom punkterna: \lambda_2 väger jämnhet mot brus');
  sgtitle(['Splinerna ' names{n}]);
  exportgraphics(fig, fullfile(par.resultsDir, ['fig6_splines_' names{n} '.png']));
end

%% 7. Val av straffvikter (från scripts/tuneLambda.m)
lambdaFile = fullfile(par.resultsDir, 'lambda.mat');
if isfile(lambdaFile)
  L = load(lambdaFile);
  [~, iS] = min(abs(L.par.gridS - L.lambdaS));
  fig = newFigure(1100, 420);
  subplot(1, 2, 1); semilogx(L.par.gridR, 1e4*L.rmseR, 'o-'); hold on; grid on;
  semilogx(L.lambdaR, 1e4*min(L.rmseR), 'r*', 'MarkerSize', 12);
  xlabel('\lambda_1'); ylabel('RMSE [bp]'); title('Steg 1: leave-one-out OIS');
  legend('', ['valt \lambda_1 = ' sprintf('%.0e', L.lambdaR)], 'Location', 'best');
  subplot(1, 2, 2); semilogx(L.par.gridQ, 1e4*L.rmseQ(:, iS), 'o-'); hold on; grid on;
  semilogx(L.lambdaQ, 1e4*min(L.rmseQ(:)), 'r*', 'MarkerSize', 12);
  xlabel('\lambda_2'); ylabel('RMSE [bp yield]');
  title(['Steg 2: leave-one-out futures (\lambda_S = ' sprintf('%.0e', L.lambdaS) ')']);
  legend('', ['valt \lambda_2 = ' sprintf('%.0e', L.lambdaQ)], 'Location', 'best');
  sgtitle(sprintf('Val av straffvikter, %d träningsdagar', numel(L.days)));
  exportgraphics(fig, fullfile(par.resultsDir, 'fig7_lambda.png'));
end

%% 8. Data: spotpris, OIS-räntor och antal instrument per dag
fig = newFigure(1100, 650);
subplot(3, 1, 1); plot(data.dates, data.spot); grid on;
ylabel('EUR/t'); title('Spotpris S (ICE EUA Daily Future)');
if hasOis
  subplot(3, 1, 2); hold on; grid on; box on;
  show = {'EUREST1M=', 'EUREST2Y=', 'EUREST5Y=', 'EUREST10Y='};
  for i = find(ismember(data.ois.tenor, show))
    plot(data.dates, 100*data.ois.rate(:, i));
  end
  ylabel('%'); title('€STR-OIS'); legend(erase(data.ois.tenor(ismember(data.ois.tenor, show)), {'EUREST', '='}), ...
         'Location', 'northwest');
end
nFut = zeros(K, 1); nOis = zeros(K, 1);
for k = 1:K
  day = selectDay(data, k, par);
  nFut(k) = numel(day.fut.T);
  if hasOis, nOis(k) = numel(day.ois.T); end
end
subplot(3, 1, 3); plot(data.dates, nFut, data.dates, nOis); grid on;
ylabel('antal'); legend('futures (efter rensning)', 'OIS', 'Location', 'best');
title('Antal instrument per dag');
exportgraphics(fig, fullfile(par.resultsDir, 'fig8_data.png'));

function fig = newFigure(w, h)
% Ny figur med ljust tema (så att sparade bilder fungerar i rapporten)
fig = figure('Position', [100 100 w h]);
try theme(fig, 'light'); catch, end      % theme finns från R2025a
end
