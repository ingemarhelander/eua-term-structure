function [e, info, nFail] = looOisGrid(data, days, par, gridL, wFun, paired)
% LOOOISGRID Leave-one-out-fel för OIS (ekv 20) för många (lambdaR, viktprofil).
%
% Som looOis, men löser steg 1 med solveRateGN (MATLAB) i stället för AMPL
% och återanvänder matriserna: för varje dag och utelämnad OIS byggs
% rateProblem en gång och sedan löses alla kombinationer, med varmstart
% längs lambda-rutnätet. parfor över dagarna.
%
% Indata:
%   data    från getData
%   days    index i data.dates
%   par     inställningar (gR, oisBands)
%   gridL   lambdaR-värden
%   wFun    cell med viktprofiler, varje @(ois) -> nO x 1 vikter w_i för
%           dagens OIS (ois från selectDay, med K, T, sched, idx).
%           E_i = lambdaR * w_i. Den utelämnade OIS:en tas bort ur w.
%   paired  false (standard): alla lambda x alla profiler, kolumn
%           l + (p-1)*numel(gridL). true: bara paren (gridL(c), wFun{c}).
% Utdata:
%   e       (antal fel) x (antal kombinationer), fel i ränta (decimalform),
%           NaN för första och sista OIS varje dag
%   info    tabell per fel: day (index i data.dates), T (löptid), band
%           (enligt par.oisBands), A (annuitet sum(delta*exp(-K*t)), ca
%           ränteduration) och tenor (kolumn i data.ois)
%   nFail   antal lösningar som inte konvergerade

if nargin < 6, paired = false; end
nL = numel(gridL); nP = numel(wFun);
if paired
  assert(nL == nP, 'paired kräver lika många lambda som profiler.');
  nCfg = nL;
else
  nCfg = nL*nP;
end
eDay = cell(numel(days), 1); iDay = eDay; fDay = zeros(numel(days), 1);
parfor n = 1:numel(days)
  warning('off', 'MATLAB:nearlySingularMatrix');   % extremt små E
  day = selectDay(data, days(n), par);          %#ok<PFBNS>
  ois = day.ois;
  nO = numel(ois.K);
  wAll = zeros(nO, nP);
  for p = 1:nP, wAll(:, p) = wFun{p}(ois); end  %#ok<PFBNS>
  en = nan(nO, nCfg);
  for i = 2:nO-1
    keep = [1:i-1, i+1:nO];
    sub = struct('K', ois.K(keep), 'T', ois.T(keep), 'sched', ois.sched(keep));
    prob = rateProblem(sub, par.gR);
    s = ois.sched(i);
    Li = splineIntegral(prob.sp, [s.t0; s.tPay]);
    price = @(xi) ois.K(i) - (exp(-Li(1, :)*xi) - exp(-Li(end, :)*xi)) / ...
                             sum(s.delta .* exp(-Li(2:end, :)*xi));
    if paired
      for c = 1:nCfg
        [xi, ~, ok] = solveRateGN(prob, gridL(c)*wAll(keep, c), []);
        fDay(n) = fDay(n) + ~ok;
        en(i, c) = price(xi);
      end
    else
      ei = nan(nL, nP);
      for p = 1:nP
        xi = [];
        for l = 1:nL                             % varmstart längs lambda
          [xi, ~, ok] = solveRateGN(prob, gridL(l)*wAll(keep, p), xi);
          fDay(n) = fDay(n) + ~ok;
          ei(l, p) = price(xi);
        end
      end
      en(i, :) = ei(:)';                         % lambda snabbast
    end
  end
  A = arrayfun(@(j) sum(ois.sched(j).delta .* exp(-ois.K(j)*ois.sched(j).tPay)), (1:nO)');
  eDay{n} = en;
  iDay{n} = table(repmat(days(n), nO, 1), ois.T(:), ...
                  discretize(ois.T(:), [0, par.oisBands, inf]), A, ois.idx(:), ...
                  'VariableNames', {'day', 'T', 'band', 'A', 'tenor'});
end
e = cell2mat(eDay); info = vertcat(iDay{:}); nFail = sum(fDay);
end
