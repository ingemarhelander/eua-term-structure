%% plotDM.m - Diebold-Mariano: kumulativ förlustskillnad över tid (rapport 4.6, ekv 24)
% Läser results/dm.mat (runDM): testdagarnas datum, den dagliga
% förlustdifferensen d_t för löptidsbandet "alla" och DM-resultatet per
% band, för spline mot bootstrap och spline mot diskretiserad, för
% futures och (om den beräknades i runDM) OIS.
%   fig15: kumulativ summa av d_t över testdagarna, en linje per
%          jämförelse, en panel för futures och en för OIS om den finns.
%          En stadigt fallande kurva betyder att splinen är bättre hela
%          tiden, ett enstaka hopp att skillnaden kommer från enstaka
%          dagar. Lodräta linjer vid decemberkontraktens förfallodagar
%          visar om hopp hänger ihop med förfallen. För futures visar
%          legenden också den genomsnittliga förbättringen i €/t
%          (dmImprovement, negativ = splinen bättre).
%   fig16: alfa (P(spline bättre än referensmetoden), ekv 24) per
%          löptidsband och för "alla", futures, en stapel per jämförelse
%          med α-etikett. Visar signifikansen.
%   fig33: splinens fördel i prissteg (0,01 €/t, -impTicks, positiv =
%          splinen bättre) per löptidsband och för "alla", futures.
%          Visar storleken; högeraxeln i € per kontrakt.
%   fig16 och fig33 har samma band, ordning, etiketter och färger.
% Kan köras från vilken mapp som helst.

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
dmFile = fullfile(par.resultsDir, 'dm.mat');
if ~isfile(dmFile)
  error('plotDM:file', '%s saknas. Kör runDM.m först.', dmFile);
end
dm = load(dmFile);
if ~exist('data', 'var'), data = getData(par); end

% Jämförelserna: namn (fält i dm.fut/dm.ois) och referensmetodens färg,
% samma som i plotMethods (referenspalettens ordning)
cmp = struct( ...
  'name',  {'bootstrap', 'diskretiserad'}, ...
  'color', {[244 114 48]/255, [0 184 148]/255});    % #f47230, #00b894

panels = struct('field', 'fut', 'name', 'futures');
if isfield(dm, 'ois')
  panels(2) = struct('field', 'ois', 'name', 'OIS');
end

period = sprintf('%s – %s', string(dm.dates(1), 'yyyy-MM-dd'), string(dm.dates(end), 'yyyy-MM-dd'));

% Decemberkontraktens förfallodagar inom testperioden (data.fut.expiry är
% konstant per kontrakt, inte per dag), för att se om hopp i kurvan
% hänger ihop med förfallen
decExpiry = unique(data.fut.expiry(month(data.fut.expiry) == 12));
decExpiry = decExpiry(decExpiry >= dm.dates(1) & decExpiry <= dm.dates(end));

%% 15. Kumulativ förlustskillnad över testdagarna (ekv 24), futures och OIS
fig = newFigure(1200, 480);
tl = tiledlayout(fig, 1, numel(panels), 'TileSpacing', 'compact', 'Padding', 'compact');
for pn = 1:numel(panels)
  ax = nexttile(tl); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
  for e = 1:numel(decExpiry)
    xline(ax, decExpiry(e), 'Color', [0.9 0.9 0.9]);
  end
  yline(ax, 0, 'Color', [0.76 0.76 0.76]);
  res = dm.(panels(pn).field);
  h = gobjects(0); leg = {};
  for c = 1:numel(cmp)
    if ~isfield(res, cmp(c).name), continue; end
    r = res.(cmp(c).name);
    dt = r.d; dt(isnan(dt)) = 0;                     % NaN-dagar räknas som 0 i cumsum
    y = 1e8 * cumsum(dt);                            % ln F -> bp: (1e4)^2
    h(end+1) = plot(ax, dm.dates, y, 'Color', cmp(c).color, 'LineWidth', 1.5); %#ok<AGROW>
    leg{end+1} = sprintf('spline − %s (α = %s, DM = %s', cmp(c).name, ... %#ok<AGROW>
      svNum(r.alpha(end), '%.2f'), svNum(r.DM(end), '%.1f'));
    if isfield(r, 'impEurT')                         % euromåttet (runDM), bara futures
      leg{end} = [leg{end} sprintf(', ≈ %s €/t', svNum(r.impEurT(end), '%.2f'))];
    end
    leg{end} = [leg{end} ')'];
  end
  legend(h, leg, 'Location', 'best');
  xlim(ax, [dm.dates(1) dm.dates(end)]);
  ylabel(ax, 'Kumulativ Σ(ε²_{spline} − ε²_{ref}) [bp²]');
  title(ax, panels(pn).name);
  subtitle(ax, 'nedåt = splinen bättre');
end
title(tl, 'Diebold–Mariano: kumulativ förlustskillnad');
subtitle(tl, ['testperioden ' period]);
exportgraphics(fig, fullfile(par.resultsDir, 'fig15_dm_cumulative.png'), 'Resolution', 300);   % skarp i rapporten

%% Gemensam bandindelning för fig16 och fig33
% Bara band med observationer i testperioden (t.ex. saknas 5-8 år eftersom
% det längsta kontraktet aldrig lämnas ut), i stigande löptid, plus "alla"
% sist och avskild med lite mellanrum. Samma x-positioner, etiketter och
% färger i båda figurerna så att de kan läsas bredvid varandra.
nBand = numel(dm.bandEdges) - 1;
alphaMat = nan(nBand, numel(cmp));
daysMat = nan(nBand, numel(cmp));
for c = 1:numel(cmp)
  alphaMat(:, c) = dm.fut.(cmp(c).name).alpha(1:nBand);
  daysMat(:, c) = dm.fut.(cmp(c).name).days(1:nBand);
end
keep = ~all(daysMat == 0 | isnan(alphaMat), 2);
daysVal = max(daysMat(keep, :), [], 2, 'omitnan');
edgesLo = dm.bandEdges(1:end-1)'; edgesLo = edgesLo(keep);
edgesHi = dm.bandEdges(2:end)'; edgesHi = edgesHi(keep);
rowsKeep = [find(keep); nBand + 1];                % band med data, sedan "alla"
nRow = numel(rowsKeep);
xBand = [1:nRow-1, nRow + 0.5];                    % mellanrum före "alla"
xSep = nRow - 0.25;                                % skiljelinje före "alla"

% Antalet dagar står en gång i underrubriken (dagar för "alla"); bara
% band som har ett annat antal dagar får "(n = …)" i etiketten
daysAll = max(arrayfun(@(c) dm.fut.(c.name).days(end), cmp));
rowLabels = arrayfun(@(lo, hi) sprintf('%s–%s år', svNum(lo, '%g'), svNum(hi, '%g')), ...
  edgesLo, edgesHi, 'UniformOutput', false);
differs = daysVal ~= daysAll;
rowLabels(differs) = arrayfun(@(s, n) sprintf('%s (n = %d)', s{1}, n), ...
  rowLabels(differs), daysVal(differs), 'UniformOutput', false);
rowLabels = [rowLabels; {'alla'}];
subtitleFut = sprintf('futures, testperioden %s (%d dagar)', period, daysAll);

%% 16. Alfa per löptidsband, futures
% α = P(spline bättre än referensmetoden), ekv 24, med etikett ovanför
% varje stapel. Signifikansen visas här; fig33 visar storleken.
alphaBar = nan(nRow, numel(cmp));
for c = 1:numel(cmp)
  alphaBar(:, c) = dm.fut.(cmp(c).name).alpha(rowsKeep);
end

fig = newFigure(1000, 480);
ax = axes(fig); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
hb = bar(ax, xBand, alphaBar, 0.8, 'EdgeColor', 'none');
for c = 1:numel(cmp), hb(c).FaceColor = cmp(c).color; end
yline(ax, 0.5, '--', 'Color', [0.4 0.4 0.4]);                   % lika bra
yline(ax, 0.05, ':', 'Color', [0.76 0.76 0.76]);
yline(ax, 0.95, ':', 'Color', [0.76 0.76 0.76]);
xline(ax, xSep, ':', 'Color', [0.6 0.6 0.6]);                   % skiljer banden från "alla"
xc = vertcat(hb.XEndPoints)';                      % nRow x jämförelse
for c = 1:numel(cmp)
  for i = 1:nRow
    if isnan(alphaBar(i, c)), continue; end
    text(ax, xc(i, c), alphaBar(i, c) + 0.02, alphaLabel(alphaBar(i, c)), ...
      'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
  end
end
ylim(ax, [0 1.1]); yticks(ax, 0:0.2:1);            % plats för etiketterna ovanför α = 1
yticklabels(ax, arrayfun(@(v) svNum(v, '%g'), 0:0.2:1, 'UniformOutput', false));   % decimalkomma
xticks(ax, xBand); xticklabels(ax, rowLabels);
xlim(ax, [xBand(1) - 0.6, xBand(end) + 0.6]);
ylabel(ax, 'α = P(spline bättre)');
title(ax, 'Diebold–Mariano: α per löptidsband');
subtitle(ax, subtitleFut);
legend(hb, {cmp.name}, 'Location', 'northwest');
exportgraphics(fig, fullfile(par.resultsDir, 'fig16_dm_alpha.png'), 'Resolution', 300);   % skarp i rapporten

%% 33. Splinens fördel i prissteg per löptidsband, futures
% Visar bara hur stor skillnaden är; signifikansen visas i fig16. Fördel =
% -impTicks, så att ett positivt värde betyder att splinen är bättre och
% ett negativt att referensmetoden är bättre.
% Inga felstaplar: intervallet för d̄ räknas om till prissteg med
% dmImprovement, sign(x)*sqrt(|x|), som är brant nära noll. Ett intervall
% för d̄ som korsar noll blir därför brett och skevt i prissteg och ger en
% missvisande bild av osäkerheten. Intervallen finns kvar i dm.mat
% (impEurLo, impEurHi).
if all(arrayfun(@(c) isfield(dm.fut.(c.name), 'impEurT'), cmp))
  tick = 0.01;                                     % €/t per prissteg (ICE)
  adv = nan(nRow, numel(cmp));
  for c = 1:numel(cmp)
    adv(:, c) = -dm.fut.(cmp(c).name).impEurT(rowsKeep) / tick;   % positiv = splinen bättre
  end

  fig = newFigure(1000, 480);
  ax = axes(fig); hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
  hb = bar(ax, xBand, adv, 0.8, 'EdgeColor', 'none');
  for c = 1:numel(cmp), hb(c).FaceColor = cmp(c).color; end
  yline(ax, 0, 'Color', [0.3 0.3 0.3]);
  xline(ax, xSep, ':', 'Color', [0.6 0.6 0.6]);   % skiljer banden från "alla"

  % y-gränser som rymmer staplarna, alltid med nollan
  lo = min([adv(:); 0]); hi = max([adv(:); 0]);
  pad = 0.1 * max(hi - lo, eps);
  yl = [lo - (lo < 0)*pad, hi + pad];
  ylim(ax, yl);
  xticks(ax, xBand); xticklabels(ax, rowLabels);
  xlim(ax, [xBand(1) - 0.6, xBand(end) + 0.6]);
  ylabel(ax, 'Splinens fördel [prissteg]');
  title(ax, 'Splinens fördel i prissteg per löptidsband');
  subtitle(ax, subtitleFut);
  legend(hb, {cmp.name}, 'Location', 'northwest');

  % Högeraxel med samma skala i € per kontrakt (1 prissteg = tick * contractSize €)
  yyaxis(ax, 'right');
  ylim(ax, yl * tick * par.contractSize);
  ylabel(ax, 'Splinens fördel [€ per kontrakt]');
  ax.YAxis(1).Color = [0.15 0.15 0.15]; ax.YAxis(2).Color = [0.15 0.15 0.15];
  yyaxis(ax, 'left');
  exportgraphics(fig, fullfile(par.resultsDir, 'fig33_dm_euro.png'), 'Resolution', 300);   % skarp i rapporten
else
  fprintf('fig33 hoppas över: impEurT saknas i %s (kör runDM igen).\n', dmFile);
end

function s = alphaLabel(a)
% Etikett för α: "> 0,99", "< 0,01", annars två decimaler med decimalkomma
if a > 0.99
  s = '> 0,99';
elseif a < 0.01
  s = '< 0,01';
else
  s = svNum(a, '%.2f');
end
end

function s = svNum(x, fmt)
% Svensk decimalkomma i stället för punkt, t.ex. till legendtexter
s = strrep(sprintf(fmt, x), '.', ',');
end

function fig = newFigure(w, h)
% Ny figur med ljust tema (så att sparade bilder fungerar i rapporten)
fig = figure('Position', [100 100 w h]);
try theme(fig, 'light'); catch, end      % theme finns från R2025a
end
