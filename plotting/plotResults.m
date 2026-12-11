%% plotResults.m - Figurer från senaste körningen av en metod
% Samma figurer för splinen (runModel) och referensmetoderna (runBootstrap,
% runDisc). Välj metod med variabeln method före körningen:
%   plotResults                       splinen,       results.mat
%   method = 'boot'; plotResults      bootstrap,     results_boot.mat
%   method = 'disc'; plotResults      diskretiserad, results_disc.mat
% method gäller bara en körning. Kan köras från vilken mapp som helst.
% Sparar PNG-filer i results/, för referensmetoderna med _boot resp. _disc
% sist i filnamnet. Figur 8 (data) beror inte på metoden och görs bara för splinen.

clearvars -except data method; clc;
if ~exist('method', 'var'), method = 'spline'; end
mthName = method; clear method;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end
hasOis = isfield(data, 'ois');
K = numel(data.dates);

% Metoden: resultatfil, kurvans f och integral, knutar och texter.
%   fEval(c, t)   f(t) för en sparad kurva
%   fInt(c, t)    int_0^t f, dvs. R(t) eller Q(t)
%   tEnd(c)       kurvans sista tidpunkt
%   knots(c, T)   knutar i figur 6 (T = instrumentens förfall)
switch mthName
  case 'spline'
    M = struct('file', 'results.mat', 'suffix', '', 'name', 'spline', ...
      'fEval', @(c, t) splineEval(c.sp, c.xi, t), ...
      'fInt',  @(c, t) splineIntegral(c.sp, t) * c.xi, ...
      'tEnd',  @(c) max(c.sp.knots), 'knots', @(c, T) c.sp.knots, ...
      'lambdaFile', 'lambda.mat', 'fig6', 'Splinerna', ...
      'piece', 'en färg per polynom', 'knot', 'knut (kurvans värde, inte data)', ...
      'fitNote', 'Kurvan ska inte gå genom punkterna: \lambda_2 väger jämnhet mot brus');
  case 'boot'
    M = struct('file', 'results_boot.mat', 'suffix', '_boot', 'name', 'bootstrap', ...
      'fEval', @bootEval, 'fInt', @bootIntegral, ...
      'tEnd',  @(c) max(c.knots), 'knots', @(c, T) c.knots, ...
      'lambdaFile', '', 'fig6', 'Bootstrapkurvorna', ...
      'piece', 'en färg per intervall (konstant)', 'knot', 'knut (kurvans värde, inte data)', ...
      'fitNote', 'Bootstrap går exakt genom punkterna (inga straffvikter)');
  case 'disc'
    M = struct('file', 'results_disc.mat', 'suffix', '_disc', 'name', 'diskretiserad', ...
      'fEval', @discEval, 'fInt', @discIntegral, ...
      'tEnd',  @(c) numel(c.f) * c.dt, 'knots', @(c, T) [0; T(:)], ...
      'lambdaFile', 'lambda_disc.mat', 'fig6', 'Diskretiserade kurvorna', ...
      'piece', 'en färg per intervall mellan förfall', 'knot', 'instrumentets förfall (kurvans värde)', ...
      'fitNote', 'Kurvan ska inte gå genom punkterna: \lambda_2 väger jämnhet mot brus');
  otherwise
    error('plotResults:method', 'Okänd metod "%s", välj spline, boot eller disc.', mthName);
end
resFile = fullfile(par.resultsDir, M.file);
if ~isfile(resFile)
  error('plotResults:file', '%s saknas. Kör motsvarande run-skript först.', resFile);
end
fprintf('Figurer för %s (%s)\n', M.name, M.file);
res = load(resFile);
curveR = res.curveR; curveQ = res.curveQ; err = res.err;
% Bootstrap går exakt genom priserna och sparar inga fel i skattningen: noll
if isfield(res, 'zS'), zS = res.zS; else, zS = zeros(K, 1); end
if isfield(res, 'zR') && ~isempty(res.zR), zR = res.zR; else, zR = repmat({0}, K, 1); end
png = @(base) fullfile(par.resultsDir, [base M.suffix '.png']);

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
    t = linspace(0, M.tEnd(c), 1000)';
    plot(t, 100*M.fEval(c, t), 'LineWidth', 1.5);
  end
  xlabel('Löptid [år]'); ylabel('%'); legend(names, 'Location', 'best');
  if p == 1, title('Räntekurva f_r'); else, title('Convenience yield f_q'); end
end
sgtitle(['Kurvor för exempeldagarna, ' M.name]);
exportgraphics(fig, png('fig1_curves'));

%% 2. Sista exempeldagen: marknad mot modell och leave-one-out-fel
k = pick(end);
day = selectDay(data, k, par);
Rfut = zeros(size(day.fut.T));
if hasOis, Rfut = M.fInt(curveR{k}, day.fut.T); end
qbar = Rfut./day.fut.T - log(day.fut.F/day.S)./day.fut.T;   % ekv 18
qbar = qbar + zS(k)./day.fut.T;                             % spotpris korrigerat, S*exp(z_S)
t = linspace(0.01, max(day.fut.T), 300)';
qModel = M.fInt(curveQ{k}, t) ./ t;                         % Q(tau)/tau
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
sgtitle(['Futures ' names{end} ', ' M.name]);
exportgraphics(fig, png('fig2_oneday'));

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
title(['Leave-one-out-fel för futures per löptid, ' M.name]);
exportgraphics(fig, png('fig3_loo_maturity'));

%% 4. Över tid: spotfel, leave-one-out-RMSE och OIS-fel
fig = newFigure(1100, 650);
subplot(3, 1, 1); plot(data.dates, 1e4*zS); grid on;
ylabel('bp'); title(['Spotfel z_S, ' M.name]);
subplot(3, 1, 2); plot(data.dates, 1e4*sqrt(mean(err.^2, 2, 'omitnan'))); grid on;
ylabel('bp av ln F'); title('Leave-one-out-RMSE för futures per dag');
if hasOis
  subplot(3, 1, 3); plot(data.dates, 1e4*cellfun(@(z) max(abs(z)), zR)); grid on;
  ylabel('bp'); title('Största OIS-felet per dag (i skattningen)');
end
exportgraphics(fig, png('fig4_time'));

%% 5. f_q över tid och löptid
tq = linspace(0, 4, 81)';
Fq = nan(numel(tq), K);
for k = 1:K
  if isempty(curveQ{k}), continue; end
  ok = tq <= M.tEnd(curveQ{k});
  Fq(ok, k) = 100*M.fEval(curveQ{k}, tq(ok));
end
fig = newFigure(1100, 420);
imagesc(datenum(data.dates), tq, Fq, 'AlphaData', ~isnan(Fq)); axis xy;
datetick('x', 'yyyy', 'keeplimits'); colorbar; clim([-4 1]);
ylabel('Löptid [år]'); title(['Convenience yield f_q [%], ' M.name]);
exportgraphics(fig, png('fig5_fq_heatmap'));

%% 6. Kurvorna för exempeldagarna: bitar mellan knutar och anpassning
% Övre raden: kurvan f(tau), en färg per intervall mellan knutarna (för
% splinen ett polynom, för bootstrap en konstant, för den diskretiserade
% kurvan intervallen mellan instrumentens förfall). Streckat: medelvärdet
% fram till tau, R(tau)/tau resp. Q(tau)/tau, som räknas ur kurvan (inte data).
% Nedre raden: marknadspriser mot modellen.
col = [0 0.45 0.74; 0.85 0.33 0.1];
for n = 1:numel(pick)
  k = pick(n);
  day = selectDay(data, k, par);
  Rfut = zeros(size(day.fut.T));
  if hasOis, Rfut = M.fInt(curveR{k}, day.fut.T); end
  qbar = Rfut./day.fut.T - log(day.fut.F/day.S)./day.fut.T;     % ekv 18
  fig = newFigure(1200, 800);

  for p = 1:2
    if p == 1, c = curveR{k}; Tk = day.ois.T; else, c = curveQ{k}; Tk = day.fut.T; end
    if isempty(c), continue; end
    subplot(2, 2, p); hold on; box on; grid on;
    kn = M.knots(c, Tk);
    for i = 1:numel(kn) - 1                         % en färg per intervall
      t = linspace(kn(i), kn(i+1) - 1e-9, 50)';     % till strax före knuten (hopp)
      h = plot(t, 100*M.fEval(c, t), 'Color', col(mod(i, 2) + 1, :), 'LineWidth', 2);
      if i == 1, hPiece = h; end
    end
    hKnot = plot(kn, 100*M.fEval(c, kn), 'k.', 'MarkerSize', 14);
    t = linspace(0.01, M.tEnd(c), 300)';
    hMean = plot(t, 100*M.fInt(c, t) ./ t, 'k--');
    xlabel('Löptid \tau [år]'); ylabel('%');
    if p == 1
      title('Räntekurva f_r(\tau), knutar vid OIS-förfall');
      legend([hPiece hKnot hMean], {['f_r(\tau), ' M.piece], ...
             M.knot, 'nollkupongränta R(\tau)/\tau (härledd)'}, ...
             'Location', 'best');
    else
      title('Convenience yield f_q(\tau), knutar vid futures förfall');
      legend([hPiece hKnot hMean], {['f_q(\tau), ' M.piece], ...
             M.knot, 'medel Q(\tau)/\tau (härlett)'}, ...
             'Location', 'best');
    end
  end

  if hasOis                                         % OIS: noterad mot modellens swapränta (ekv 15)
    subplot(2, 2, 3); hold on; box on; grid on;
    Kmod = zeros(size(day.ois.K));
    for i = 1:numel(Kmod)
      s = day.ois.sched(i);
      D = exp(-M.fInt(curveR{k}, [s.t0; s.tPay]));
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
  t = linspace(0.01, M.tEnd(curveQ{k}), 300)';
  plot(t, 100*M.fInt(curveQ{k}, t) ./ t, 'k--', 'LineWidth', 1.2);
  plot(day.fut.T, 100*(qbar + zS(k)./day.fut.T), 'o');
  xlabel('Löptid [år]'); ylabel('%');
  legend('modell: Q(\tau)/\tau (samma som streckad ovan)', ...
         'marknad: ekv 18 med spotpris S e^{z_S}', 'Location', 'best');
  title(sprintf('Futures: implicit yield, z_S = %.1f bp', 1e4*zS(k)));
  subtitle(M.fitNote);
  sgtitle([M.fig6 ' ' names{n}]);
  exportgraphics(fig, png(['fig6_splines_' names{n}]));
end

%% 7. Val av straffvikter (från scripts/tuneLambda.m resp. tuneLambdaDisc.m, inte för bootstrap)
lambdaFile = fullfile(par.resultsDir, M.lambdaFile);
if ~isempty(M.lambdaFile) && isfile(lambdaFile)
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
  sgtitle(sprintf('Val av straffvikter, %s, %d träningsdagar', M.name, numel(L.days)));
  exportgraphics(fig, png('fig7_lambda'));
end

%% 8. Data: spotpris, OIS-räntor och antal instrument per dag (samma för alla metoder)
if ~strcmp(mthName, 'spline'), return; end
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
exportgraphics(fig, png('fig8_data'));

function fig = newFigure(w, h)
% Ny figur med ljust tema (så att sparade bilder fungerar i rapporten)
fig = figure('Position', [100 100 w h]);
try theme(fig, 'light'); catch, end      % theme finns från R2025a
end
