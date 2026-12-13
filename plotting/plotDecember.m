%% plotDecember.m - Figurer för december-viktningen i steg 2
% Läser results/december.mat (scripts/tuneDecember.m) och results/weightsFut.mat
% (scripts/tuneWeightsFut.m). Kan köras från vilken mapp som helst.
% Alla fel är leave-one-out-RMSE i ln F (prisfelet, ekv 23) i bp.
%   fig27: alla viktmetoder på utvärderingsperioden mot lika vikter (DM-test)
%   fig28: varför december: likviditet och fel per löptid för december- och övriga kontrakt
%   fig29: valet av wND: felet som funktion av wND för olika exponenter b
%   fig30: totala straffet: lambdaQ x lambdaS för den valda profilen

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end
D = load(fullfile(par.resultsDir, 'december.mat'));
M = load(fullfile(par.resultsDir, 'weightsFut.mat'));

% Färger (validerad palett): blå = december-viktningen, grå = lika vikter
blue = hex('#257de0'); orange = hex('#f47230'); gray = hex('#9c9c9c'); ink = hex('#3a3a3a');
ramp = hex({'#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e'});
ordinal = ramp([2 4 5 7], :);                          % en nyans per exponent b
rmse = @(e) 1e4*sqrt(mean(e.^2, 'omitnan'));
bands = [0 0.5 1 2 3 5];
bandLab = {'<0,5', '0,5-1', '1-2', '2-3', '3-5'};
nW = numel(D.gridW); nB = numel(D.gridB);
pEq = D.iEqW + (D.iEqB-1)*nW;                          % kolumn i D.eE: lika vikter
pCf = D.iCfW + (D.iCfB-1)*nW;                          % kolumn i D.eE: vald profil (bäst på valperioden)
style = @(ax) set(ax, 'Box', 'off', 'TickDir', 'out', 'GridColor', [0.85 0.85 0.85], ...
                  'GridAlpha', 1, 'XColor', ink, 'YColor', ink, 'FontSize', 10);

%% fig27: alla metoder på utvärderingsperioden, procent mot lika vikter
r = M.res(M.res.krit == "lnF", :);
eM = M.E{2}; iM = M.IE{2};
iL = find(r.val == "lika");
keep = setdiff(2:height(r), iL);                       % utan config.m (gamla) och lika själv
name = r.val(keep); val = r.utvard(keep);
dm = nan(size(keep)); pv = dm;
for i = 1:numel(keep), [dm(i), pv(i)] = dmTest(eM(:, keep(i)), eM(:, iL), iM); end
rel = 100*(val / r.utvard(iL) - 1);
[rel, o] = sort(rel); name = name(o); pv = pv(o); val = val(o);

figure(27); clf; set(gcf, 'Color', 'w', 'Position', [100 100 820 420]);
ax = axes; hold on;
for i = 1:numel(rel)
  c = gray;
  if pv(i) < 0.05, c = blue .* (rel(i) < 0) + orange .* (rel(i) >= 0); end
  barh(i, rel(i), 0.6, 'FaceColor', c, 'EdgeColor', 'none');
  s = sprintf('%.2f bp, p = %.3f', val(i), pv(i));
  if rel(i) < 0, text(rel(i) - 0.3, i, s, 'HorizontalAlignment', 'right', 'FontSize', 9, 'Color', ink);
  else,          text(rel(i) + 0.3, i, s, 'HorizontalAlignment', 'left',  'FontSize', 9, 'Color', ink); end
end
xline(0, 'Color', ink);
set(ax, 'YTick', 1:numel(rel), 'YTickLabel', name, 'YDir', 'reverse'); style(ax); grid on;
xlim([min(rel) - 9, max(rel) + 9]);
xlabel('Prisfel mot lika vikter [%]  (negativt = bättre)');
title(sprintf('Viktmetoder, utvärderingsperioden (lika vikter: %.2f bp)', r.utvard(iL)));
subtitle('blå/orange: signifikant bättre/sämre än lika (Diebold-Mariano, p < 0,05), grå: ej signifikant');
exportgraphics(gcf, fullfile(par.resultsDir, 'fig27_dec_methods.png'), 'Resolution', 150);

%% fig28: varför december
% Andel kontraktsdagar med handel (volym > 0), alla dagar, samma rensning som selectDay
X = load(fullfile(par.root, 'data', 'fut_extra.mat'));
Tm = days(data.fut.expiry(:)' - data.dates(:)) / 365;     % dagar x kontrakt
ok = ~isnan(data.fut.price) & data.fut.price > 0 & Tm >= par.minT;
isDecM = repmat(month(data.fut.expiry(:)') == 12, numel(data.dates), 1);
traded = ~isnan(X.extra.ACVOL_UNS) & X.extra.ACVOL_UNS > 0;
bM = discretize(Tm, bands);
share = nan(numel(bandLab), 2);
for b = 1:numel(bandLab)
  for d = 1:2
    m = ok & bM == b & isDecM == (d == 1);
    if nnz(m) >= 50, share(b, d) = 100*mean(traded(m)); end
  end
end

% Fel per löptidsband, utvärderingsperioden
bE = discretize(D.iE.T, bands);
err = nan(numel(bandLab), 2, 2); nObs = zeros(numel(bandLab), 2);   % band x (dec, övr) x (lika, dec-vikt)
for b = 1:numel(bandLab)
  for d = 1:2
    m = bE == b & D.iE.isDec == (d == 1) & ~isnan(D.eE(:, pEq));
    nObs(b, d) = nnz(m);
    if nObs(b, d) >= 50
      err(b, d, 1) = rmse(D.eE(m, pEq)); err(b, d, 2) = rmse(D.eE(m, pCf));
    end
  end
end

figure(28); clf; set(gcf, 'Color', 'w', 'Position', [100 100 1250 420]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
ax = nexttile; hold on;
h = bar(share, 0.8, 'EdgeColor', 'none');
h(1).FaceColor = blue; h(2).FaceColor = orange;
set(ax, 'XTick', 1:numel(bandLab), 'XTickLabel', bandLab); style(ax); grid on;
ylim([0 125]); yticks(0:20:100); ylabel('Kontraktsdagar med handel [%]'); xlabel('Löptid [år]');
legend({'december', 'mars/juni/sep'}, 'Location', 'north', 'Orientation', 'horizontal', 'Box', 'off');
title('Likviditet: andel dagar med handel');
tt = {'Decemberkontrakt', 'Mars-, juni- och septemberkontrakt'};
for d = 1:2
  ax = nexttile; hold on;
  h = bar(squeeze(err(:, d, :)), 0.8, 'EdgeColor', 'none');
  h(1).FaceColor = gray; h(2).FaceColor = blue;
  for b = 1:numel(bandLab)
    if ~isnan(err(b, d, 1))
      text(b, max(err(b, d, :)) + 0.4, sprintf('n=%d', nObs(b, d)), 'HorizontalAlignment', 'center', ...
           'FontSize', 8, 'Color', ink);
    end
  end
  set(ax, 'XTick', 1:numel(bandLab), 'XTickLabel', bandLab); style(ax); grid on;
  xlabel('Löptid [år]'); ylabel('LOO-RMSE ln F [bp]');
  title(sprintf('%s: %.2f \\rightarrow %.2f bp', tt{d}, ...
        rmse(D.eE(D.iE.isDec == (d == 1), pEq)), rmse(D.eE(D.iE.isDec == (d == 1), pCf))));
  legend({'lika vikter', 'december-viktning'}, 'Location', 'northwest', 'Box', 'off');
end
linkaxes(tl.Children(1:2), 'y');
title(tl, 'Varför december-viktningen ger lägre prisfel (utvärderingsperioden)');
exportgraphics(gcf, fullfile(par.resultsDir, 'fig28_dec_why.png'), 'Resolution', 150);

%% fig29: felet som funktion av wND, en linje per exponent b
figure(29); clf; set(gcf, 'Color', 'w', 'Position', [100 100 1150 440]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
per = {D.bestV, D.scoreE}; perName = {'Valperioden (här väljs wND, b och \lambda)', 'Utvärderingsperioden'};
for k = 1:2
  ax = nexttile; hold on;
  Y = per{k};
  for ib = 1:nB
    plot(D.gridW, Y(:, ib), '-o', 'Color', ordinal(ib, :), 'LineWidth', 2, 'MarkerSize', 5, ...
         'MarkerFaceColor', ordinal(ib, :), 'DisplayName', sprintf('b = %g', D.gridB(ib)));
    text(D.gridW(end)*1.08, Y(end, ib), sprintf('b = %g', D.gridB(ib)), 'Color', ink, 'FontSize', 9);
  end
  yline(Y(D.iEqW, D.iEqB), '--', 'Color', gray, 'LineWidth', 1.5, 'HandleVisibility', 'off');
  text(D.gridW(1), Y(D.iEqW, D.iEqB), ' lika vikter', 'VerticalAlignment', 'bottom', 'Color', ink, 'FontSize', 9);
  plot(D.gridW(D.iCfW), Y(D.iCfW, D.iCfB), 'o', 'MarkerSize', 14, 'LineWidth', 2, 'Color', orange, ...
       'DisplayName', sprintf('vald: b = %g, wND = %g (%.2f bp)', D.gridB(D.iCfB), D.gridW(D.iCfW), Y(D.iCfW, D.iCfB)));
  [mv, mi] = min(Y(:)); [mw, mb] = ind2sub(size(Y), mi);
  plot(D.gridW(mw), mv, 'kx', 'MarkerSize', 12, 'LineWidth', 2, ...
       'DisplayName', sprintf('minimum: b = %g, wND = %g (%.2f bp)', D.gridB(mb), D.gridW(mw), mv));
  set(ax, 'XScale', 'log', 'XTick', [0.03 0.1 0.3 1 3]); style(ax); grid on;
  xlim([D.gridW(1)/1.2, D.gridW(end)*1.6]);
  xlabel('wND = vikt på mars/juni/sep relativt december'); ylabel('LOO-RMSE ln F [bp]');
  title(perName{k});
  legend('Location', 'north', 'Box', 'off');
end
title(tl, 'w_j = T_j^b \cdot (1 för december, annars wND), \lambda_Q och \lambda_S valda för varje (b, wND)');
exportgraphics(gcf, fullfile(par.resultsDir, 'fig29_dec_wnd.png'), 'Resolution', 150);

%% fig30: totala straffet lambdaQ x lambdaS för den valda profilen
figure(30); clf; set(gcf, 'Color', 'w', 'Position', [100 100 1150 800]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
lq = log10(D.gridQ); ls = log10(D.gridS);
H = {D.scoreV(:, :, D.iCfW, D.iCfB), D.lamE};
[~, iq0] = min(abs(lq - log10(par.lambdaQ))); [~, is0] = min(abs(ls - log10(par.lambdaS)));
for k = 1:2
  ax = nexttile;
  Z = H{k};
  imagesc(ls, lq, Z); set(ax, 'YDir', 'normal'); hold on;
  colormap(ax, interp1(linspace(0, 1, size(ramp, 1)), ramp, linspace(0, 1, 256)));
  clim([min(Z(:)), min(Z(:)) + 2]); cb = colorbar; cb.Label.String = 'LOO-RMSE ln F [bp]';
  for i = 1:numel(lq)
    for j = 1:numel(ls)
      c = 'k'; if Z(i, j) > min(Z(:)) + 1.2, c = 'w'; end
      text(ls(j), lq(i), sprintf('%.2f', Z(i, j)), 'HorizontalAlignment', 'center', 'FontSize', 7, 'Color', c);
    end
  end
  [~, mi] = min(Z(:)); [qi, si] = ind2sub(size(Z), mi);
  plot(ls(si), lq(qi), 'kx', 'MarkerSize', 14, 'LineWidth', 2);
  plot(ls(is0), lq(iq0), 'o', 'MarkerSize', 18, 'LineWidth', 2, 'Color', orange);
  xlabel('log_{10} \lambda_S (spotfel)'); ylabel('log_{10} \lambda_Q (futuresfel)');
  title(strtok(perName{k}, '(')); subtitle(sprintf('minimum %.2f bp (x), config.m %.2f bp (o)', Z(qi, si), Z(iq0, is0)));
  style(ax);
end
% Snitt genom config.m-punkten
ax = nexttile; hold on;
plot(lq, H{1}(:, is0), '-o', 'Color', blue, 'LineWidth', 2, 'MarkerFaceColor', blue, 'DisplayName', 'valperioden');
plot(lq, H{2}(:, is0), '-o', 'Color', orange, 'LineWidth', 2, 'MarkerFaceColor', orange, 'DisplayName', 'utvärderingsperioden');
xline(log10(par.lambdaQ), '--', 'Color', ink, 'HandleVisibility', 'off');
style(ax); grid on; legend('Location', 'north', 'Box', 'off');
xlabel('log_{10} \lambda_Q'); ylabel('LOO-RMSE ln F [bp]');
title(sprintf('\\lambda_Q, med \\lambda_S = 10^{%g}', ls(is0)));
ax = nexttile; hold on;
% Skillnad mot värdet vid valt lambdaS (kurvorna är nästan platta, olika nivåer)
plot(ls, H{1}(iq0, :) - H{1}(iq0, is0), '-o', 'Color', blue, 'LineWidth', 2, 'MarkerFaceColor', blue, 'DisplayName', 'valperioden');
plot(ls, H{2}(iq0, :) - H{2}(iq0, is0), '-o', 'Color', orange, 'LineWidth', 2, 'MarkerFaceColor', orange, 'DisplayName', 'utvärderingsperioden');
xline(log10(par.lambdaS), '--', 'Color', ink, 'HandleVisibility', 'off');
style(ax); grid on; legend('Location', 'north', 'Box', 'off'); ylim([-0.1 0.1]);
xlabel('log_{10} \lambda_S'); ylabel('Skillnad mot \lambda_S = 10^6 [bp]');
title(sprintf('\\lambda_S, med \\lambda_Q = 10^{%g}', lq(iq0)));
title(tl, sprintf('Straffen för december-viktningen (b = %g, wND = %g); färgskalan visar minimum till minimum + 2 bp', D.gridB(D.iCfB), D.gridW(D.iCfW)));
exportgraphics(gcf, fullfile(par.resultsDir, 'fig30_dec_lambda.png'), 'Resolution', 150);

fprintf('Figurer sparade i %s (fig27-fig30)\n', par.resultsDir);

%% Hjälpfunktioner
function c = hex(h)
if ischar(h), h = {h}; end
c = cell2mat(cellfun(@(s) sscanf(s(2:end), '%2x%2x%2x')' / 255, h(:), 'UniformOutput', false));
end

function [stat, p] = dmTest(e1, e2, info)
% Diebold-Mariano på daglig MSE i ln F, Newey-West-varians (som tuneDecember)
[~, ~, id] = unique(info.day);
L1 = accumarray(id, e1.^2, [], @(x) mean(x, 'omitnan'));
L2 = accumarray(id, e2.^2, [], @(x) mean(x, 'omitnan'));
d = L1 - L2; d = d(~isnan(d));
N = numel(d); h = floor(4*(N/100)^(2/9));
dc = d - mean(d); s = sum(dc.^2)/N;
for j = 1:h, s = s + 2*(1 - j/(h + 1)) * sum(dc(1+j:end).*dc(1:end-j))/N; end
stat = mean(d) / sqrt(s/N);
p = erfc(abs(stat)/sqrt(2));
end
