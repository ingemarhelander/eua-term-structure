function [e, info] = looFutGrid(data, days, par, gridQ, gridS, wFun, paired)
% LOOFUTGRID Leave-one-out-fel för futures (ekv 21-23) för många (lambdaQ, lambdaS, viktprofil).
%
% Som looFutures, men med vikter per kontrakt och utan att bygga om
% splinen för varje kombination: för varje dag och utelämnat kontrakt
% byggs matriserna en gång och sedan löses KKT-systemet (fitConvYield) för
% alla kombinationer. R(T) tas från steg 1 med par.lambdaR och
% par.oisWeights (solveRateGN, samma lösning som fitRateCurve). parfor över dagarna.
%
%   min  xi'*H*xi + 1/2 lambdaQ * sum w_j z_j^2 + 1/2 lambdaS zS^2
%
% Indata:
%   data, days, par   som looOisGrid
%   gridQ, gridS      lambdaQ- och lambdaS-värden
%   wFun              cell med viktprofiler, varje @(fut) -> nq x 1 vikter.
%                     fut har F, T, idx och isDec (true för decemberkontrakt),
%                     och dagens värden ur data.fut.extra om det finns
%                     (t.ex. ACVOL_UNS, BID, ASK).
%   paired            false (standard): alla lambdaQ x lambdaS x profiler,
%                     kolumn q + (s-1)*nQ + (p-1)*nQ*nS. true: bara
%                     trippeln (gridQ(c), gridS(c), wFun{c}).
% Utdata:
%   e      (antal fel) x (antal kombinationer), fel i ln F, NaN för
%          första och sista kontraktet varje dag. Fel i yield: e ./ info.T
%   info   tabell per fel: day, T, isDec, col (kolumn i data.fut)

if nargin < 7, paired = false; end
nQ = numel(gridQ); nS = numel(gridS); nP = numel(wFun);
if paired
  assert(nQ == nS && nS == nP, 'paired kräver lika många av varje.');
  nCfg = nQ;
else
  nCfg = nQ*nS*nP;
end
isDecAll = cellfun(@(r) r(5) == 'Z', data.fut.ric);   % CFI2Z6^2: Z = december
eDay = cell(numel(days), 1); iDay = eDay;
parfor n = 1:numel(days)
  warning('off', 'MATLAB:nearlySingularMatrix');
  day = selectDay(data, days(n), par);          %#ok<PFBNS>
  fut = day.fut;
  fut.isDec = isDecAll(fut.idx)';              %#ok<PFBNS>
  if isfield(data.fut, 'extra')                 % t.ex. volym och bud/sälj (loadData, futFields)
    xf = fieldnames(data.fut.extra);
    for ii = 1:numel(xf)
      fut.(xf{ii}) = data.fut.extra.(xf{ii})(days(n), fut.idx)';
    end
  end
  T = fut.T(:); nq = numel(T);
  % Steg 1: R(T_j)
  w1 = par.oisWeights(discretize(day.ois.T, [0, par.oisBands, inf]));
  prob = rateProblem(day.ois, par.gR);
  xiR = solveRateGN(prob, par.lambdaR*w1(:), []);
  Rfut = splineIntegral(prob.sp, T) * xiR;
  wAll = zeros(nq, nP);
  for p = 1:nP, wAll(:, p) = wFun{p}(fut); end  %#ok<PFBNS>
  en = nan(nq, nCfg);
  for j = 2:nq-1
    keep = [1:j-1, j+1:nq];
    Tk = T(keep); m = numel(Tk);
    sp = splineMatrices([0; Tk], par.gQ);
    nX = 4*sp.n; nC = size(sp.Aeq, 1);
    qbar = Rfut(keep)./Tk - log(fut.F(keep)/day.S)./Tk;      % ekv 18
    A = [sp.Aeq, zeros(nC, m+1); splineIntegral(sp, Tk)./Tk, eye(m), -1./Tk];
    rhs = [zeros(nX+m+1, 1); zeros(nC, 1); qbar];
    Lj = splineIntegral(sp, T(j));
    KKT = [blkdiag(2*sp.H, zeros(m+1)), A'; A, zeros(nC+m)];
    iz = nX + (1:m); iS = nX + m + 1;
    lnF = @(sol) log(fut.F(j)) - (log(day.S) + sol(iS) + Rfut(j) - Lj*sol(1:nX));
    ej = nan(1, nCfg);
    for c = 1:nCfg
      if paired
        iq = c; is = c; ip = c;
      else
        [iq, is, ip] = ind2sub([nQ, nS, nP], c);
      end
      K = KKT;
      K(sub2ind(size(K), iz, iz)) = gridQ(iq) * wAll(keep, ip);
      K(iS, iS) = gridS(is);
      ej(c) = lnF(K \ rhs);
    end
    en(j, :) = ej;
  end
  eDay{n} = en;
  iDay{n} = table(repmat(days(n), nq, 1), T, fut.isDec(:), fut.idx(:), ...
                  'VariableNames', {'day', 'T', 'isDec', 'col'});
end
e = cell2mat(eDay); info = vertcat(iDay{:});
end
