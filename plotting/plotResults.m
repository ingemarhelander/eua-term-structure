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
t = linspace(min(day.fut.T), max(day.fut.T), 300)';
qModel = (splineIntegral(curveQ{k}.sp, t) * curveQ{k}.xi - zS(k)) ./ t;
fig = newFigure(1100, 420);
subplot(1, 2, 1); hold on; box on; grid on;
plot(t, 100*qModel, 'LineWidth', 1.5);
plot(day.fut.T, 100*qbar, 'o');
xlabel('Löptid [år]'); ylabel('%'); legend('modell', 'marknad (ekv 18)');
title('Implicit yield');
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

function fig = newFigure(w, h)
% Ny figur med ljust tema (så att sparade bilder fungerar i rapporten)
fig = figure('Position', [100 100 w h]);
try theme(fig, 'light'); catch, end      % theme finns från R2025a
end
