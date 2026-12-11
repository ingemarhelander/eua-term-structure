%% plotWeightsFut.m - Figurer för vikterna på futuresfelen (scripts/tuneWeightsFut.m)
% Läser results/weightsFut.mat, så jämförelsen behöver inte köras om.
% Kan köras från vilken mapp som helst. Alla fel är leave-one-out, bp.
%   fig23: bästa per metod på valperioden, relativt lika vikter, båda kriterierna
%   fig24: utvärderingsperioden per metod med DM-test mot config.m
%   fig25: potens (w = T^beta) och brus (rho) som funktion av parametern
%   fig26: fria bandvikter och GLS-vikterna, som vikt på prisfelet e_j (ln F)

clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
S = load(fullfile(par.resultsDir, 'weightsFut.mat'));
nK = numel(S.crit);
critText = struct('yield', 'RMSE i yield (e/T)', 'lnF', 'RMSE i ln F');
iEq = find(strcmp(S.names, 'lika'));

%% fig23: bästa per metod på valperioden, procent mot lika vikter
figure(23); clf;
tiledlayout(1, nK, 'TileSpacing', 'compact');
for k = 1:nK
  v = S.best(S.pick(:, k), k);
  rel = 100*(v / S.best(iEq, k) - 1);
  nexttile;
  barh(categorical(S.fams, S.fams), rel); grid on;
  set(gca, 'YDir', 'reverse');
  xlabel('% mot lika vikter (negativt = bättre)');
  title(sprintf('%s, valperioden (lika: %.2f bp)', critText.(S.crit{k}), S.best(iEq, k)));
end
exportgraphics(gcf, fullfile(par.resultsDir, 'fig23_fut_methods.png'), 'Resolution', 150);

%% fig24: utvärderingsperioden
figure(24); clf;
tiledlayout(1, nK, 'TileSpacing', 'compact');
for k = 1:nK
  r = S.res(S.res.krit == S.crit{k}, :);
  ref = r.utvard(1);                                   % config.m
  rel = 100*(r.utvard / ref - 1);
  nexttile; hold on;
  b = barh(categorical(r.val, r.val), rel);
  b.FaceColor = 'flat';
  for i = 1:height(r)
    if ~isnan(r.p(i)) && r.p(i) < 0.05
      b.CData(i, :) = [0.85 0.33 0.1] .* (rel(i) > 0) + [0.2 0.6 0.2] .* (rel(i) <= 0);
    else
      b.CData(i, :) = [0.6 0.6 0.6];
    end
  end
  set(gca, 'YDir', 'reverse'); grid on; box on;
  xlabel('% mot config.m (negativt = bättre)');
  title(sprintf('%s, utvärdering (config.m: %.2f bp)', critText.(S.crit{k}), ref));
  subtitle('grön/röd: signifikant bättre/sämre (DM, p < 0,05), grå: ej signifikant');
end
exportgraphics(gcf, fullfile(par.resultsDir, 'fig24_fut_eval.png'), 'Resolution', 150);

%% fig25: potens och brus
figure(25); clf;
tiledlayout(1, 2, 'TileSpacing', 'compact');
fam = {'potens', 'brus'}; lab = {'\beta  (w = T^\beta, 0 = lika i yield, 2 = lika i ln F)', ...
                               '\rho [år]  (Var e = \sigma_p^2 + \sigma_y^2 T^2, \rho = \sigma_p/\sigma_y)'};
for f = 1:2
  idx = find(strcmp(S.famOf, fam{f}));
  x = cellfun(@(s) sscanf(regexprep(s, '.*=', ''), '%g'), S.names(idx));
  if f == 1, idx = [idx, iEq]; x = [x, 0]; end
  [x, o] = sort(x); idx = idx(o);
  nexttile; hold on;
  for k = 1:nK
    plot(x, 100*(S.best(idx, k) / S.best(iEq, k) - 1), 'o-', 'DisplayName', critText.(S.crit{k}));
  end
  if f == 2, set(gca, 'XScale', 'log'); end
  yline(0, 'k--', 'HandleVisibility', 'off'); grid on; box on;
  xlabel(lab{f}); ylabel('% mot lika vikter, valperioden'); legend('Location', 'best');
end
exportgraphics(gcf, fullfile(par.resultsDir, 'fig25_fut_power.png'), 'Resolution', 150);

%% fig26: fria bandvikter och GLS som vikt på prisfelet, w/T^2
Tm = [0.15 0.37 0.75 1.5 2.5 4 6];
figure(26); clf; hold on;
for k = 1:nK
  v = exp(S.free(k).logw) ./ Tm.^2;
  semilogy(Tm, v / v(4), 'o-', 'DisplayName', sprintf('fria vikter, valda på %s', S.crit{k}));
end
semilogy(Tm, (1 ./ Tm.^2) / (1 / Tm(4)^2), 'k--', 'DisplayName', 'lika i yield (idag), 1/T^2');
semilogy(Tm, ones(size(Tm)), 'k:', 'DisplayName', 'lika i ln F');
set(gca, 'YScale', 'log'); grid on; box on;
xlabel('Löptid [år] (bandets mitt)'); ylabel('relativ vikt på e_j^2, 1-2 år = 1');
title('Fria bandvikter som vikt på prisfelet');
legend('Location', 'best');
exportgraphics(gcf, fullfile(par.resultsDir, 'fig26_fut_free.png'), 'Resolution', 150);

fprintf('Figurer sparade i %s (fig23-fig26)\n', par.resultsDir);
