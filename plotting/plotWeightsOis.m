%% plotWeightsOis.m - Figurer för valet av lambdaR och bandvikter w (steg 1)
% Läser results/weightsOis.mat från scripts/tuneWeightsOis.m, så sökningen
% behöver inte köras om. Kan köras från vilken mapp som helst.
% Alla RMSE är leave-one-out på OIS (ekv 20), oviktade, i bp.
%   fig11: RMSE mot lambdaR, en kurva per viktprofil (träning)
%   fig12: RMSE över (w kort, w mellan) för några fasta lambdaR (träning)
%   fig13: bästa RMSE per viktprofil och lambdaR som ger den (träning)
%   fig14: RMSE per löptidsband på testperioden för de jämförda valen

clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
S = load(fullfile(par.resultsDir, 'weightsOis.mat'));
gridL = S.gridL; gridW = S.gridW; W = S.W; rmse = 1e4*S.rmse;   % bp
nB = size(W, 2);
assert(nB == 3, 'Figurerna förutsätter tre band (par.oisBands med två gränser).');
edges = [0, S.par.oisBands, inf];
bandName = {sprintf('<%g år', edges(2)), sprintf('%g-%g år', edges(2), edges(3)), ...
            sprintf('>%g år', edges(3))};
nW = numel(gridW);
cmap = parula(256);
snap = @(w) arrayfun(@(x) gridW(find(abs(log10(gridW) - log10(x)) == ...
                     min(abs(log10(gridW) - log10(x))), 1)), w(:));   % närmaste punkt i rutnätet
profIdx = @(wk, wm) find(W(:, 1) == snap(wk) & W(:, 2) == snap(wm));
lo = gridW(1); hi = gridW(end); mlo = sqrt(lo); mhi = sqrt(hi);   % kant och halvvägs i log

%% fig11: RMSE mot lambda för några profiler (närmaste punkter i rutnätet)
prof = [1 1; lo 1; mlo 1; mhi 1; hi 1; 1 lo; 1 hi; lo lo; hi lo];
prof = unique([snap(prof(:, 1)), snap(prof(:, 2))], 'rows', 'stable');
figure(11); clf;
cols = lines(size(prof, 1));
hold on;
for p = 1:size(prof, 1)
  j = profIdx(prof(p, 1), prof(p, 2));
  style = '-'; if p > size(cols, 1)/2 + 2, style = '--'; end   % lines() upprepar färger efter 7
  semilogx(gridL, rmse(:, j), [style 'o'], 'Color', cols(p, :), 'LineWidth', 1 + (p == 1), ...
           'MarkerSize', 4, 'DisplayName', sprintf('w = [%.3g  %.3g  1]', prof(p, 1), prof(p, 2)));
end
set(gca, 'XScale', 'log'); grid on; box on;
yl = ylim; ylim([yl(1), min(12, yl(2))]);
xlabel('\lambda_1'); ylabel('RMSE [bp]');
title(sprintf('Leave-one-out OIS, träning: w = [%s, %s, %s]', bandName{:}));
legend('Location', 'northwest');
exportgraphics(gcf, fullfile(par.resultsDir, 'fig11_weights_lambda.png'), 'Resolution', 150);

%% fig12: RMSE över viktprofilerna för fasta lambda (fyra jämnt fördelade i rutnätet)
showL = gridL(round(linspace(1, numel(gridL), 4)));
figure(12); clf;
tiledlayout(1, numel(showL), 'TileSpacing', 'compact');
lim = [min(rmse(:)), min(rmse(:)) + min(2, range(rmse(:)))];   % samma färgskala, högst 2 bp
for s = 1:numel(showL)
  [~, l] = min(abs(log10(gridL) - log10(showL(s))));
  R = reshape(rmse(l, :), nW, nW);                       % (w kort, w mellan)
  nexttile;
  imagesc(log10(gridW), log10(gridW), R', lim); axis xy square;
  colormap(cmap);
  [m, im] = min(R(:)); [a, b] = ind2sub(size(R), im);
  hold on; plot(log10(gridW(a)), log10(gridW(b)), 'rx', 'MarkerSize', 10, 'LineWidth', 2);
  plot(0, 0, 'wo', 'MarkerSize', 8, 'LineWidth', 1.5);
  title(sprintf('\\lambda_1 = %.2g, min %.3f bp', gridL(l), m));
  xlabel(['log_{10} w, ' bandName{1}]);
  if s == 1, ylabel(['log_{10} w, ' bandName{2}]); end
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'RMSE [bp] (avklippt)';
sgtitle(sprintf('Leave-one-out OIS, träning. w(%s) = 1, x = bästa, o = lika vikter', bandName{3}));
exportgraphics(gcf, fullfile(par.resultsDir, 'fig12_weights_grid.png'), 'Resolution', 150);

%% fig13: bästa RMSE per profil och vilket lambda som ger den
[rBest, iL] = min(rmse, [], 1);
figure(13); clf;
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile;
imagesc(log10(gridW), log10(gridW), reshape(rBest, nW, nW)'); axis xy square; colorbar;
hold on; plot(0, 0, 'wo', 'MarkerSize', 8, 'LineWidth', 1.5);
xlabel(['log_{10} w, ' bandName{1}]); ylabel(['log_{10} w, ' bandName{2}]);
title('RMSE [bp] med bästa \lambda_1 per profil');
nexttile;
imagesc(log10(gridW), log10(gridW), reshape(log10(gridL(iL)), nW, nW)'); axis xy square;
cb = colorbar; cb.Label.String = 'log_{10} \lambda_1';
hold on; plot(0, 0, 'wo', 'MarkerSize', 8, 'LineWidth', 1.5);
xlabel(['log_{10} w, ' bandName{1}]);
title('bästa \lambda_1 per profil');
sgtitle(sprintf('Leave-one-out OIS, träning. w(%s) = 1, o = lika vikter', bandName{3}));
exportgraphics(gcf, fullfile(par.resultsDir, 'fig13_weights_best.png'), 'Resolution', 150);

%% fig14: testperioden per band
nC = size(S.cand, 1);
perBand = zeros(nC, nB + 1);
for c = 1:nC
  for b = 1:nB
    perBand(c, b) = 1e4*sqrt(mean(S.eTest(S.bandTest == b, c).^2, 'omitnan'));
  end
  perBand(c, end) = 1e4*sqrt(mean(S.eTest(:, c).^2, 'omitnan'));
end
figure(14); clf;
bar(categorical([bandName, {'alla'}], [bandName, {'alla'}]), perBand');
grid on; ylabel('RMSE [bp]');
lab = arrayfun(@(c) sprintf('%s: \\lambda_1 = %.1e, w = [%s]', S.cand{c, 1}, S.cand{c, 2}, ...
               num2str(S.cand{c, 3}, '%.3g ')), 1:nC, 'UniformOutput', false);
legend(lab, 'Location', 'northeast');
title('Leave-one-out OIS på testperioden, per löptidsband');
exportgraphics(gcf, fullfile(par.resultsDir, 'fig14_weights_test.png'), 'Resolution', 150);

fprintf('Figurer sparade i %s (fig11-fig14)\n', par.resultsDir);
