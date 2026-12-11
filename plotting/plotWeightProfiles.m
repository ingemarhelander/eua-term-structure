%% plotWeightProfiles.m - Figurer för släta viktprofiler på OIS (scripts/tuneWeightProfiles.m)
% Läser results/weightProfiles.mat, så sökningen behöver inte köras om.
% Kan köras från vilken mapp som helst.
%   fig21: kriteriet (bästa lambda per profil) mot gamma, en kurva per Tc,
%          w_i = min(T_i/Tc, 1)^gamma. gamma > 0: korta OIS får större fel.
%   fig22: leave-one-out-RMSE per OIS-löptid på testperioden, vinnaren
%          enligt RMSE mot lika vikter

clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
S = load(fullfile(par.resultsDir, 'weightProfiles.mat'));
nK = numel(S.crit);
critText = struct('RMSE', 'RMSE alla OIS', 'lang', 'RMSE OIS med T \geq 1 år', ...
                  'pris', 'RMSE i pris (A\cdote)');

%% fig21: kriteriet mot gamma per Tc
figure(21); clf;
tiledlayout(1, nK, 'TileSpacing', 'compact');
fam = S.prm(:, 1); Tc = S.prm(:, 2); g = S.prm(:, 3);
TcList = unique(Tc(fam == 1));
cols = parula(numel(TcList) + 1);
for k = 1:nK
  v = min(S.score(:, :, k), [], 1);                 % bästa lambda per profil
  nexttile; hold on;
  for t = 1:numel(TcList)
    j = find(fam == 1 & Tc == TcList(t));
    [gs, o] = sort([0; g(j)]);
    vs = [v(1), v(j)];                              % gamma = 0 är lika vikter
    plot(gs, vs(o), 'o-', 'Color', cols(t, :), 'MarkerSize', 4, ...
         'DisplayName', sprintf('T_c = %g år', TcList(t)));
  end
  yline(v(1), 'k--', 'lika vikter', 'HandleVisibility', 'off');
  js = find(fam == 2);
  for j = js'
    plot(g(j), v(j), 'kp', 'MarkerSize', 10, 'MarkerFaceColor', 'y', ...
         'DisplayName', sprintf('spread, gamma = %g', g(j)));
  end
  [vb, jb] = min(v);
  plot(g(jb), vb, 'rx', 'MarkerSize', 12, 'LineWidth', 2, 'DisplayName', 'bästa');
  lo = min(v); hi = v(1) + 2*(v(1) - lo) + 0.02;
  ylim([lo - 0.1*(hi - lo), hi]);
  grid on; box on;
  xlabel('\gamma  (> 0: korta OIS får större fel)'); ylabel('bp');
  title(sprintf('%s, träning', critText.(S.crit{k})));
  if k == 1, legend('Location', 'best'); end
end
sgtitle('Leave-one-out OIS, w_i = min(T_i/T_c, 1)^\gamma, bästa \lambda_1 per profil');
exportgraphics(gcf, fullfile(par.resultsDir, 'fig21_profiles.png'), 'Resolution', 150);

%% fig22: per löptid på testperioden, RMSE-vinnaren mot lika vikter
info = S.infoTe;
[ten, ~, ti] = unique(info.tenor);
T = accumarray(ti, info.T, [], @median);
r = zeros(numel(ten), 2);
for c = 1:2
  r(:, c) = 1e4*sqrt(accumarray(ti, S.eTe(:, c).^2, [], @(x) mean(x, 'omitnan')));
end
keep = ~all(isnan(r), 2) & r(:, 1) > 0;
figure(22); clf;
bar(r(keep, :));
lab = arrayfun(@(t) sprintf('%.2g', t), T(keep), 'UniformOutput', false);
set(gca, 'XTickLabel', lab); grid on;
xlabel('OIS-löptid [år]'); ylabel('RMSE [bp]');
legend(sprintf('%s, \\lambda_1 = %.2g', S.cName{1}, S.cL(1)), ...
       sprintf('lika vikter, \\lambda_1 = %.2g', S.cL(2)), 'Location', 'northeast');
title(sprintf('Leave-one-out OIS per löptid, testperioden (DM = %.2f, p = %.3f)', S.dm(1, 1), S.dm(1, 2)));
exportgraphics(gcf, fullfile(par.resultsDir, 'fig22_profiles_tenor.png'), 'Resolution', 150);

fprintf('Figurer sparade i %s (fig21, fig22)\n', par.resultsDir);
