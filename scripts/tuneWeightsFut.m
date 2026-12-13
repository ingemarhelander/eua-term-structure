%% tuneWeightsFut.m - Vikter på futuresfelen (steg 2): jämför metoder med leave-one-out
% Kan köras från vilken mapp som helst (ca 40 min med 14 kärnor). Figurer:
% plotting/plotWeightsFut.m. Problemet (fitConvYield, ekv 19) med vikt per kontrakt:
%   min  xi'*H*xi + 1/2 lambdaQ * sum w_j z_j^2 + 1/2 lambdaS zS^2,   z_j = e_j/T_j (yield)
% Vikten på prisfelet e_j (ln F) är w_j/T_j^2. Teori (MAP): w_j/T_j^2 ~ 1/Var(e_j).
% Varje viktprofil normeras per dag till geometriskt medel 1, så att lambdaQ
% har samma skala för alla profiler. R(T) från steg 1 med config.m.
%
% Metoder (w på z_j^2):
%   lika       w = 1 (idag: lika i yield, dvs. Var(e_j) ~ T_j^2)
%   potens     w = T^beta, beta = -1..3 (beta = 2: lika i ln F)
%   brus       w = T^2/(rho^2 + T^2): Var(e) = sp^2 + sy^2 T^2, rho = sp/sy [år]
%   gls        w = T^2/sigma(T)^2, sigma(T) skattad ur leave-one-out-felen per
%              löptid på valperioden (två iterationer, feasible GLS)
%   handel     w = T^b * (1 om kontraktet handlades, annars wNT), volym ACVOL_UNS
%   volym      w = T^b * (relativ volym)^a
%   spread     w = T^2/(s^2 + c^2)^a, s = (ask - bid)/F, c = 5 bp, saknad s från löptiden
%   december   w = T * (wND om inte december)
%   fria       en vikt per löptidsband (7 band), optimerad med fminsearch
%              (övre gräns för vad löptidsvikter kan ge, risk för överanpassning)
% Kriterier (leave-one-out, bp): yield = RMSE e/T (ekv 21), lnF = RMSE e (ekv 23).
% Val på valperioden (var par.looStepF:e dag), jämförelse på alla dagar i
% utvärderingsperioden mot config.m och lika vikter (Diebold-Mariano).

clearvars -except data; clc;
root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
addpath(fullfile(root, 'src'), fullfile(root, 'config'));
par = config();
if ~exist('data', 'var'), data = getData(par); end

%% Volym och bud/sälj (läses från Excel första gången)
extraFile = fullfile(par.root, 'data', 'fut_extra.mat');
if ~isfile(extraFile)
  d2 = loadData(par.dataFile, par.oisFile, par.oisField, {'ACVOL_UNS', 'BID', 'ASK'});
  assert(isequal(d2.dates, data.dates) && isequal(d2.fut.ric, data.fut.ric));
  extra = d2.fut.extra; save(extraFile, 'extra');
end
load(extraFile, 'extra');
dataX = data; dataX.fut.extra = extra;

valDays = find(data.dates <= par.trainEnd);
valDays = valDays(1:par.looStepF:end)';
evalDays = find(data.dates > par.trainEnd)';
gridQ = par.gridFQ; gridS = par.gridFS;
nQ = numel(gridQ); nS = numel(gridS);
crit = {'yield', 'lnF'}; nK = numel(crit);

% Spread som funktion av löptid (median på valperioden), för kontrakt utan bud/sälj
Tall = []; rsAll = [];
for k = valDays
  day = selectDay(data, k, par);
  rs = (extra.ASK(k, day.fut.idx) - extra.BID(k, day.fut.idx))' ./ day.fut.F;
  Tall = [Tall; day.fut.T]; rsAll = [rsAll; rs]; %#ok<AGROW>
end
ok = rsAll > 0;
sEdges = [0 0.25 0.5 1 2 3 5 inf];
sMed = arrayfun(@(b) median(rsAll(ok & Tall >= sEdges(b) & Tall < sEdges(b+1))), 1:numel(sEdges)-1);
sFill = @(T) reshape(sMed(discretize(T, sEdges)), [], 1);

% Hjälpfunktioner för profilerna (anonyma, så att parfor-arbetarna kan köra dem)
normGeo = @(w) w(:) / exp(mean(log(w(:))));              % geometriskt medel 1 per dag
norm1 = @(f) @(fut) normGeo(f(fut));
traded = @(f) ~isnan(f.ACVOL_UNS(:)) & f.ACVOL_UNS(:) > 0;
vol0 = @(f) fillmissing(f.ACVOL_UNS(:), 'constant', 0);
relVol = @(f) (vol0(f) + 1) / median(vol0(f) + 1);
fixS = @(s, fill) s .* (s > 0) + fill .* ~(s > 0);
spreadOf = @(f) fixS(fillmissing((f.ASK(:) - f.BID(:)) ./ f.F(:), 'constant', 0), sFill(f.T(:)));
bandFun = @(logw, edges) norm1(@(f) reshape(exp(logw(discretize(f.T(:), edges))), [], 1));

%% Profiler
P = struct('name', {}, 'fam', {}, 'fun', {});
add = @(P, name, fam, f) [P, struct('name', name, 'fam', fam, 'fun', norm1(f))];
P = add(P, 'lika', 'lika', @(f) ones(numel(f.T), 1));
for b = setdiff(-1:0.25:3, 0)
  P = add(P, sprintf('potens b=%g', b), 'potens', @(f) f.T(:).^b);
end
for rho = [0.1 0.2 0.35 0.5 0.75 1 1.5 2 3]
  P = add(P, sprintf('brus rho=%g', rho), 'brus', @(f) f.T(:).^2 ./ (rho^2 + f.T(:).^2));
end
for b = [0 1]
  for wNT = [0.1 0.3]
    P = add(P, sprintf('handel b=%g wNT=%g', b, wNT), 'handel', ...
            @(f) f.T(:).^b .* (traded(f) + ~traded(f)*wNT));
  end
  for a = [0.25 0.5]
    P = add(P, sprintf('volym b=%g a=%g', b, a), 'volym', @(f) f.T(:).^b .* relVol(f).^a);
  end
end
for a = [0.5 1]
  P = add(P, sprintf('spread a=%g', a), 'spread', ...
          @(f) f.T(:).^2 ./ (spreadOf(f).^2 + 5e-4^2).^a);
end
for wND = [0.3 3]
  P = add(P, sprintf('december wND=%g', wND), 'december', ...
          @(f) f.T(:) .* (f.isDec(:) + ~f.isDec(:)*wND));
end

%% GLS: skatta sigma(T) ur leave-one-out-felen, två iterationer
gEdges = [0 0.25 0.5 1 1.5 2 3 4 5 inf];
wPrev = P(1).fun;
for it = 1:2
  [eG, iG] = looFutGrid(dataX, valDays, par, gridQ, 1e4, {wPrev});
  [~, q] = min(critValue(eG, iG, 'lnF'));                 % bästa lambdaQ för profilen
  e = eG(:, q); r = ~isnan(e);
  Tb = zeros(1, numel(gEdges)-1); sb = Tb;
  for b = 1:numel(gEdges)-1
    rb = r & iG.T >= gEdges(b) & iG.T < gEdges(b+1);
    Tb(b) = mean(iG.T(rb)); sb(b) = sqrt(mean(e(rb).^2));
  end
  sig = @(T) exp(interp1(log(Tb), log(sb), log(min(max(T, Tb(1)), Tb(end)))));
  fprintf('GLS iteration %d: sigma(T) [bp] = %s vid T = %s\n', it, num2str(1e4*sb, '%6.1f'), num2str(Tb, '%6.2f'));
  wPrev = norm1(@(f) f.T(:).^2 ./ sig(f.T(:)).^2);
  P = [P, struct('name', sprintf('gls iter %d', it), 'fam', 'gls', 'fun', wPrev)]; %#ok<AGROW>
end
nP = numel(P);
fprintf('%d profiler x %d lambdaQ x %d lambdaS, %d valdagar\n', nP, nQ, nS, numel(valDays));

%% Rutnät på valperioden
tic;
[eV, infoV] = looFutGrid(dataX, valDays, par, gridQ, gridS, {P.fun});
fprintf('Rutnät klart på %.0f s\n', toc);
score = zeros(nQ, nS, nP, nK);
for k = 1:nK
  score(:, :, :, k) = reshape(critValue(eV, infoV, crit{k}), nQ, nS, nP);
end
best = squeeze(min(min(score, [], 1), [], 2));            % nP x nK

%% Fria vikter per löptidsband (fminsearch på log-vikterna, lambdaS = 1e4)
fEdges = [0 0.25 0.5 1 2 3 5 inf];
optDays = valDays(1:2:end);                               % hälften av valdagarna, för tiden
free = struct('crit', crit, 'logw', [], 'val', []);
for k = 1:nK
  % Start: GLS-vikterna medel per band, band 4 (1-2 år) = 1 som normering
  Tm = [0.15 0.37 0.75 1.5 2.5 4 6];
  x0 = log(Tm.^2 ./ sig(Tm).^2); x0 = x0 - x0(4); x0(4) = [];
  obj = @(x) freeObj(x, dataX, optDays, par, gridQ, fEdges, crit{k}, bandFun);
  tic;
  [x, v] = fminsearch(obj, x0, optimset('MaxFunEvals', 250, 'Display', 'off'));
  free(k).logw = [x(1:3), 0, x(4:end)]; free(k).val = v;
  fprintf('Fria vikter (%s) på %.0f s: w = %s\n', crit{k}, toc, num2str(exp(free(k).logw), '%7.3g'));
  P = [P, struct('name', sprintf('fria (%s)', crit{k}), 'fam', 'fria', ...
                 'fun', bandFun(free(k).logw, fEdges))]; %#ok<AGROW>
end
% Fria vikterna på hela valperioden och hela rutnätet
[eF, infoF] = looFutGrid(dataX, valDays, par, gridQ, gridS, {P(end-1:end).fun});
score(:, :, nP+1:nP+2, :) = 0;
for k = 1:nK
  score(:, :, nP+1:nP+2, k) = reshape(critValue(eF, infoF, crit{k}), nQ, nS, 2);
end
nP = numel(P);
best = squeeze(min(min(score, [], 1), [], 2));

%% Bästa per familj och kriterium
fams = unique({P.fam}, 'stable');
fprintf('\nBästa per metod på valperioden [bp] (lambdaQ, lambdaS valda för varje):\n');
fprintf('%-10s %-24s %9s | %-24s %9s\n', 'metod', 'bäst på yield', 'yield', 'bäst på lnF', 'lnF');
pick = zeros(numel(fams), nK);
for m = 1:numel(fams)
  idx = find(strcmp({P.fam}, fams{m}));
  for k = 1:nK, [~, j] = min(best(idx, k)); pick(m, k) = idx(j); end
  fprintf('%-10s %-24s %9.3f | %-24s %9.3f\n', fams{m}, P(pick(m, 1)).name, best(pick(m, 1), 1), ...
          P(pick(m, 2)).name, best(pick(m, 2), 2));
end

%% Utvärderingsperioden: varje metods bästa mot config.m (lika, lambdaQ, lambdaS från config)
fprintf('\nUtvärderingsperioden (%d dagar), DM mot config.m (lambdaQ = %.0e, lambdaS = %.0e, lika):\n', ...
        numel(evalDays), par.lambdaQ, par.lambdaS);
res = table();
for k = 1:nK
  cQ = par.lambdaQ; cS = par.lambdaS; cW = {P(1).fun}; cN = {'config.m'};
  for m = 1:numel(fams)
    p = pick(m, k);
    Sk = score(:, :, p, k); [~, i] = min(Sk(:)); [q, s] = ind2sub(size(Sk), i);
    cQ(end+1) = gridQ(q); cS(end+1) = gridS(s); cW{end+1} = P(p).fun; cN{end+1} = P(p).name; %#ok<SAGROW>
  end
  [eE, infoE] = looFutGrid(dataX, evalDays, par, cQ, cS, cW, true);
  vE = critValue(eE, infoE, crit{k});
  fprintf('\nKriterium %s:\n%-24s %8s %8s %9s %9s %8s %7s\n', crit{k}, 'val', 'lambdaQ', 'lambdaS', ...
          'valper.', 'utvärd.', 'DM', 'p');
  for c = 1:numel(cQ)
    if c == 1, vV = NaN; dmS = NaN; dmP = NaN;
    else
      vV = best(pick(c-1, k), k);
      [dmS, dmP] = dmTest(eE(:, c), eE(:, 1), infoE, crit{k});
    end
    fprintf('%-24s %8.2g %8.2g %9.3f %9.3f %8.2f %7.3f\n', cN{c}, cQ(c), cS(c), vV, vE(c), dmS, dmP);
    res = [res; table(string(crit{k}), string(cN{c}), cQ(c), cS(c), vV, vE(c), dmS, dmP, ...
           'VariableNames', {'krit', 'val', 'lambdaQ', 'lambdaS', 'valper', 'utvard', 'DM', 'p'})]; %#ok<AGROW>
  end
  E{k} = eE; IE{k} = infoE; %#ok<SAGROW>
end
fprintf('DM < 0: metoden bättre än config.m på utvärderingsperioden. p < 0,05: signifikant.\n');

names = {P.name}; famOf = {P.fam};
save(fullfile(par.resultsDir, 'weightsFut.mat'), 'par', 'gridQ', 'gridS', 'names', 'famOf', 'crit', ...
     'score', 'best', 'pick', 'fams', 'free', 'fEdges', 'res', 'E', 'IE', 'valDays', 'evalDays', 'sMed', 'sEdges');

%% Hjälpfunktioner
function v = freeObj(x, data, days, par, gridQ, edges, crit, bandFun)
% Bästa kriterievärdet över lambdaQ (lambdaS = 1e4) för fria bandvikter
logw = [x(1:3), 0, x(4:end)];
[e, info] = looFutGrid(data, days, par, gridQ, 1e4, {bandFun(logw, edges)});
v = min(critValue(e, info, crit));
end

function v = critValue(e, info, crit)
% Kriteriets värde [bp] för varje kolumn i e (fel i ln F)
switch crit
  case 'yield', v = sqrt(mean((e ./ info.T).^2, 1, 'omitnan'));
  case 'lnF',   v = sqrt(mean(e.^2, 1, 'omitnan'));
end
v = 1e4*v;
end

function [stat, p] = dmTest(e1, e2, info, crit)
% Diebold-Mariano: förlust per dag under kriteriet, Newey-West-varians
[g, ~, dayId] = unique(info.day);
L = zeros(numel(g), 2);
for t = 1:numel(g)
  r = dayId == t;
  L(t, :) = [critValue(e1(r), info(r, :), crit), critValue(e2(r), info(r, :), crit)].^2;
end
d = L(:, 1) - L(:, 2); d = d(~isnan(d));
N = numel(d); h = floor(4*(N/100)^(2/9));
dc = d - mean(d); s = sum(dc.^2)/N;
for j = 1:h, s = s + 2*(1 - j/(h + 1)) * sum(dc(1+j:end).*dc(1:end-j))/N; end
stat = mean(d) / sqrt(s/N);
p = erfc(abs(stat)/sqrt(2));
end
