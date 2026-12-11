%% plotMethods.m - Jämför splinen med referensmetoderna (rapport 4.6)
% Läser results.mat (runModel), results_boot.mat (runBootstrap) och
% results_disc.mat (runDisc).
% Kan köras från vilken mapp som helst. Sparar PNG-filer i results/ och
% skriver felen per löptid som tabell i kommandofönstret.
%   fig9:  f_r och f_q för exempeldagarna, en kurva per metod
%   fig11: nollkupongräntorna R(T)/T och Q(T)/T för exempeldagarna,
%          dvs medelvärdet av f_r resp. f_q från 0 till T
%   fig12: som fig11 men med marknadsobservationerna (nollkupongräntor
%          bootstrappade ur OIS och implicit yield qbar, ekv 18)
%   fig10: leave-one-out-fel för futures per löptid på testperioden,
%          RMSE och medelfel i ln F (ekv 23)
%   fig13: leave-one-out-fel för OIS per löptid på testperioden,
%          RMSE och medelfel i ränta (ekv 20). Kräver errOis: runModel och
%          runDisc beräknar det bara med par.looOis = true. Metoder utan
%          OIS-fel hoppas över i figuren.
%   fig14: som fig12 men utan division med T, dvs R(T) och Q(T) - z_S
% Ny metod: lägg till en rad i mth med
% resultatfil, färg, en funktion som ger f(tau) och en som ger int_0^T f
% ur en sparad kurva.

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end

% Metoderna. Färgen följer metoden i alla figurer (referenspalettens ordning).
mth = struct( ...
  'name',  {'spline', 'bootstrap', 'diskretiserad'}, ...
  'file',  {'results.mat', 'results_boot.mat', 'results_disc.mat'}, ...
  'color', {[37 125 224]/255, [244 114 48]/255, [0 184 148]/255}, ...  % #257de0, #f47230, #00b894
  'fEval', {@(c, t) splineEval(c.sp, c.xi, t), @bootEval, @discEval}, ...
  'iEval', {@(c, t) splineIntegral(c.sp, t) * c.xi, @bootIntegral, @discIntegral});
nM = numel(mth);
res = cell(nM, 1);
for m = 1:nM
  f = fullfile(par.resultsDir, mth(m).file);
  if ~isfile(f)
    error('plotMethods:file', '%s saknas. Kör runModel, runBootstrap och runDisc först.', f);
  end
  vars = intersect({'curveR', 'curveQ', 'err', 'errOis', 'zS'}, who('-file', f));
  res{m} = load(f, vars{:});
  if ~isfield(res{m}, 'errOis'), res{m}.errOis = []; end
  if ~isfield(res{m}, 'zS'), res{m}.zS = zeros(numel(data.dates), 1); end  % bootstrap: exakt
end
iBoot = find(strcmp({mth.name}, 'bootstrap'));            % marknadens nollkupongräntor (fig12)

pick = arrayfun(@(d) find(data.dates >= d, 1), ...       % samma exempeldagar som plotResults
                datetime({'2021-06-01', '2022-10-03', '2024-06-03', '2026-12-01'}));
names = cellstr(string(data.dates(pick), 'yyyy-MM-dd'));

%% 9, 11, 12 och 14. Kurvorna för exempeldagarna, en färg per metod
% Övre raden räntekurvan, nedre raden convenience yield. fig9 visar
% terminsräntorna f_r och f_q, fig11 nollkupongräntorna R(T)/T och Q(T)/T
% (int_0^T f / T, ingen spotjustering zS). Alla metoder har knutar i
% instrumentens förfall. Kurvan beräknas även strax före varje knut, så att
% hopp i f ritas lodrätt.
% fig12 är fig11 med marknadsobservationerna inlagda:
%   övre raden: marknadens nollkupongränta R(T_i)/T_i vid OIS-förfallen,
%     bootstrappad ur OIS (OIS-noteringarna är par-räntor, inte nollkupong)
%   nedre raden: implicit yield qbar_j (ekv 18) vid futures förfall, med
%     samma bootstrappade R. Kurvorna ritas här som (Q(T) - z_S)/T, det som
%     anpassas mot qbar_j i steg 2 (ekv 19), så att jämförelsen stämmer.
% fig14 är fig12 utan division med T: R(T) = -ln D(T) och Q(T) - z_S
% (ränta·år, dimensionslöst). Bootstrap interpolerar R och Q linjärt, så
% dess kurvor är raka mellan knutarna här, men nivån döljer skillnaderna
% mellan metoderna. Som jämförelse till fig12.
kinds = struct( ...
  'file',   {'fig9_methods_curves.png', 'fig11_methods_zero.png', ...
             'fig12_methods_zero_market.png', 'fig14_methods_cum_market.png'}, ...
  'ylabel', {{'Räntekurva f_r [%]', 'Convenience yield f_q [%]'}, ...
             {'Nollkupongränta R(T)/T [%]', 'Medel Q(T)/T [%]'}, ...
             {'Nollkupongränta R(T)/T [%]', '(Q(T) - z_S)/T [%]'}, ...
             {'R(T) [ränta·år]', 'Q(T) - z_S [ränta·år]'}}, ...
  'market', {false, false, true, true}, ...
  'cum',    {false, false, false, true});     % true: int_0^T f utan division med T
for kd = 1:numel(kinds)
  if kinds(kd).market && isempty(iBoot), continue; end
  hMkt = gobjects(0);
  fig = newFigure(1400, 650);
  tl = tiledlayout(fig, 2, numel(pick), 'TileSpacing', 'compact', 'Padding', 'compact');
  h = gobjects(nM, 1);
  if kinds(kd).cum, sc = 1; else, sc = 100; end          % ränta·år resp. procent
  for p = 1:2
    for n = 1:numel(pick)
      k = pick(n);
      day = selectDay(data, k, par);
      if p == 1, Tk = day.ois.T; else, Tk = day.fut.T; end
      t = unique([linspace(0, Tk(end), 1000)'; Tk; Tk - 1e-9]);
      ax = nexttile(tl); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
      yline(ax, 0, 'Color', [0.76 0.76 0.76]);            % nollinje
      yr = 0;                                              % y-värden för axelgränserna (fig12)
      for m = nM:-1:1                                      % splinen överst
        if p == 1, c = res{m}.curveR{k}; else, c = res{m}.curveQ{k}; end
        if isempty(c), continue; end
        if kd == 1
          y = mth(m).fEval(c, t);
        else
          I = mth(m).iEval(c, t);
          if kinds(kd).market && p == 2, I = I - res{m}.zS(k); end
          if kinds(kd).cum
            y = I;
          else
            y = I ./ t;
            y(t == 0) = mth(m).fEval(c, 0);                % gränsvärdet f(0)
            if kinds(kd).market && p == 2, y(t == 0) = NaN; end   % zS/T -> oändligt
          end
        end
        h(m) = plot(ax, t, sc*y, 'Color', mth(m).color, 'LineWidth', 1.5);
        yr = [yr; y(t >= Tk(1))];                          %#ok<AGROW>
      end
      if kinds(kd).market                                 % marknadsobservationer
        cB = res{iBoot}.curveR{k};
        yObs = mth(iBoot).iEval(cB, Tk);                   % R(T) bootstrappad ur OIS
        if p == 2, yObs = yObs - log(day.fut.F / day.S); end   % Q(T_j), ekv 6 och 18
        if ~kinds(kd).cum, yObs = yObs ./ Tk; end
        hMkt = plot(ax, Tk, sc*yObs, 'o', 'Color', 'k', 'MarkerFaceColor', 'w', 'MarkerSize', 4);
        if p == 2 && ~kinds(kd).cum                        % zS/T blåser upp änden före första förfallet
          yr = [yr; yObs];                                 %#ok<AGROW>
          lo = min(yr); hi = max(yr); pad = 0.1*(hi - lo);
          ylim(ax, 100*[lo - pad, hi + pad]);
        end
      end
      xlim(ax, [0 Tk(end)]);
      if p == 1, title(ax, names{n}); end
      if n == 1, ylabel(ax, kinds(kd).ylabel{p}); end
    end
  end
  xlabel(tl, 'Löptid [år]');
  if isempty(hMkt)
    lg = legend(h, {mth.name}, 'Orientation', 'horizontal');
  else
    lg = legend([h; hMkt], [{mth.name}, {'marknad (R bootstrappad ur OIS, implicit yield ekv 18)'}], ...
                'Orientation', 'horizontal');
  end
  lg.Layout.Tile = 'north';
  exportgraphics(fig, fullfile(par.resultsDir, kinds(kd).file));
end

%% 10. Leave-one-out-fel för futures per löptid på testperioden (ekv 23)
% Bara observationer som alla metoder har, så att metoderna jämförs på
% samma kontrakt och dagar (som i Diebold-Mariano, ekv 24).
T = days(data.fut.expiry - data.dates) / 365;
edges = [0 0.5 1 2 3 5 8];                               % samma band som fig3
nB = numel(edges) - 1;
test = data.dates > par.trainEnd;
ok = repmat(test, 1, size(T, 2));
for m = 1:nM, ok = ok & ~isnan(res{m}.err); end
rmse = nan(nB, nM); bias = nan(nB, nM); nObs = zeros(nB, 1);
for b = 1:nB
  in = ok & T >= edges(b) & T < edges(b+1);
  nObs(b) = nnz(in);
  for m = 1:nM
    rmse(b, m) = sqrt(mean(res{m}.err(in).^2));
    bias(b, m) = mean(res{m}.err(in));
  end
end
rmseTot = arrayfun(@(m) sqrt(mean(res{m}.err(ok).^2)), 1:nM);
biasTot = arrayfun(@(m) mean(res{m}.err(ok)), 1:nM);
period = sprintf('%s – %s', string(data.dates(find(test, 1)), 'yyyy-MM-dd'), ...
                 string(data.dates(find(test, 1, 'last')), 'yyyy-MM-dd'));

labels = compose('%g-%g år', edges(1:end-1)', edges(2:end)');
keep = nObs > 0;                    % tomma band (längsta kontraktet lämnas aldrig ut)
labels = labels(keep); rmse = rmse(keep, :); bias = bias(keep, :); nObs = nObs(keep);
plotLoo(labels, rmse, bias, rmseTot, biasTot, mth, 'bp av ln F', ...
        ['Leave-one-out-fel för futures per löptid, testperioden ' period], ...
        fullfile(par.resultsDir, 'fig10_methods_loo.png'));

% Samma siffror som tabell
fprintf('Leave-one-out-fel futures, testperioden %s, bp av ln F\n', period);
fprintf('(samma %d observationer för alla metoder)\n', nnz(ok));
tab = table(string(labels), nObs, 'VariableNames', {'löptid', 'n'});
for m = 1:nM
  tab.(['RMSE ' mth(m).name]) = round(1e4*rmse(:, m), 1);
  tab.(['medel ' mth(m).name]) = round(1e4*bias(:, m), 1);
end
disp(tab);
for m = 1:nM
  fprintf('Totalt %-14s RMSE %5.1f   medel %5.1f\n', mth(m).name, 1e4*rmseTot(m), 1e4*biasTot(m));
end

%% 13. Leave-one-out-fel för OIS per löptid på testperioden (ekv 20)
% Räntekurvan utvärderas separat mot OIS-räntorna (rapport 4.6), eftersom
% ett fel i R till stor del tas upp av Q och knappt syns i futurespriserna.
% Felet är K - K*_{-i} i ränta. Kolumnerna i errOis följer data.ois.tenor,
% en stapelgrupp per löptid. Första och sista OIS för dagen lämnas aldrig
% ut, så de löptiderna saknas oftast. Som i fig10 används bara
% observationer som alla metoder med OIS-fel har.
hasO = arrayfun(@(m) ~isempty(res{m}.errOis) && any(~isnan(res{m}.errOis(test, :)), 'all'), 1:nM);
if ~all(hasO)
  warning('plotMethods:ois', ['Inga leave-one-out-fel för OIS på testperioden för: %s. ' ...
          'Kör runModel/runDisc med par.looOis = true.'], strjoin({mth(~hasO).name}, ', '));
end
if ~any(hasO), return; end
mO = find(hasO);

% Löptiderna i stigande ordning, t.ex. 'EUREST18M=' -> 18M = 1,5 år
tok = regexp(data.ois.tenor(:), '(\d+)([WMY])', 'tokens', 'once');
unit = struct('W', 7/365, 'M', 1/12, 'Y', 1);
yrs = cellfun(@(t) str2double(t{1}) * unit.(t{2}), tok);
[~, ord] = sort(yrs);
labelsO = cellfun(@(t) [t{1} t{2}], tok(ord), 'UniformOutput', false);

okO = repmat(test, 1, numel(yrs));
for m = mO, okO = okO & ~isnan(res{m}.errOis); end
nT = numel(ord);
rmseO = nan(nT, numel(mO)); biasO = rmseO; nObsO = zeros(nT, 1);
for b = 1:nT
  in = okO(:, ord(b));
  nObsO(b) = nnz(in);
  for i = 1:numel(mO)
    e = res{mO(i)}.errOis(in, ord(b));
    rmseO(b, i) = sqrt(mean(e.^2));
    biasO(b, i) = mean(e);
  end
end
rmseOTot = arrayfun(@(m) sqrt(mean(res{m}.errOis(okO).^2)), mO);
biasOTot = arrayfun(@(m) mean(res{m}.errOis(okO)), mO);

keepO = nObsO > 0;
labelsO = labelsO(keepO); rmseO = rmseO(keepO, :); biasO = biasO(keepO, :); nObsO = nObsO(keepO);
plotLoo(labelsO, rmseO, biasO, rmseOTot, biasOTot, mth(mO), 'bp', ...
        ['Leave-one-out-fel för OIS per löptid, testperioden ' period], ...
        fullfile(par.resultsDir, 'fig13_methods_loo_ois.png'));

% Samma siffror som tabell
fprintf('\nLeave-one-out-fel OIS, testperioden %s, bp\n', period);
fprintf('(samma %d observationer för alla metoder)\n', nnz(okO));
tab = table(string(labelsO), nObsO, 'VariableNames', {'löptid', 'n'});
for i = 1:numel(mO)
  tab.(['RMSE ' mth(mO(i)).name]) = round(1e4*rmseO(:, i), 2);
  tab.(['medel ' mth(mO(i)).name]) = round(1e4*biasO(:, i), 2);
end
disp(tab);
for i = 1:numel(mO)
  fprintf('Totalt %-14s RMSE %5.2f   medel %5.2f\n', mth(mO(i)).name, 1e4*rmseOTot(i), 1e4*biasOTot(i));
end

function plotLoo(labels, rmse, bias, rmseTot, biasTot, mth, yLab, ttlText, file)
% Leave-one-out-fel per löptid (fig10, fig13): RMSE och medelfel, en stapel
% per metod. rmse och bias är nLöptider x nMetoder i decimalform, ritas i bp.
fig = newFigure(1200, 480);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
vals = {rmse, bias};  tots = {rmseTot, biasTot};
ttl = {'RMSE', 'Medelfel (marknad - modell)'};
for p = 1:2
  ax = nexttile(tl); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
  hb = bar(ax, categorical(labels, labels), 1e4*vals{p}, 0.7, 'EdgeColor', 'none');
  for m = 1:numel(mth), hb(m).FaceColor = mth(m).color; end
  ylabel(ax, yLab);
  title(ax, ttl{p});
  txt = arrayfun(@(m) sprintf('%s %.3g bp', mth(m).name, 1e4*tots{p}(m)), 1:numel(mth), 'UniformOutput', false);
  subtitle(ax, ['Totalt: ' strjoin(txt, ', ')]);
end
lg = legend(hb, {mth.name}, 'Orientation', 'horizontal');
lg.Layout.Tile = 'north';
title(tl, ttlText);
exportgraphics(fig, file);
end

function fig = newFigure(w, h)
% Ny figur med ljust tema (så att sparade bilder fungerar i rapporten)
fig = figure('Position', [100 100 w h]);
try theme(fig, 'light'); catch, end      % theme finns från R2025a
end
