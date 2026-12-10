function dm = dieboldMariano(d)
% DIEBOLDMARIANO Diebold-Mariano-test för förlustdifferens (rapport ekv 24-25).
%
% Testar H0: E[d_t] = 0, dvs att två metoder har samma förväntade förlust.
% d_t är förlustdifferensen (metod A - metod B) för dag t, t.ex. ett
% medelkvadratfel över kontrakten den dagen (se dmLossDiff). Variansen av
% medelvärdet skattas med Newey-West (Bartlett-kärna, bandbredd enligt
% Newey & West 1994) för att hantera autokorrelation mellan dagar.
% NaN (dagar utan observationer i bandet) utesluts.
%
% Indata:
%   d      T x 1 förlustdifferens per dag
% Utdata:
%   dm.n     antal dagar som ingår
%   dm.dBar  medelvärde
%   dm.lag   antal lags i Newey-West
%   dm.se    Newey-West-standardfel för dm.dBar
%   dm.DM    teststatistika, dm.dBar / dm.se
%   dm.p     p-värde, tvåsidigt (normalapproximation)

d = d(~isnan(d));
n = numel(d);
dm.n = n;
if n < 2
  dm.dBar = NaN; dm.lag = NaN; dm.se = NaN; dm.DM = NaN; dm.p = NaN;
  return;
end

dm.dBar = mean(d);
dm.lag  = max(0, floor(4*(n/100)^(2/9)));   % Newey-West (1994) tumregel
x = d - dm.dBar;
v = mean(x.^2);
for l = 1:dm.lag
  w = 1 - l/(dm.lag + 1);                   % Bartlett-kärna
  v = v + 2*w*mean(x(1+l:end) .* x(1:end-l));
end
dm.se = sqrt(max(v, 0)/n);                  % max(.,0): numerisk säkerhet
dm.DM = dm.dBar / dm.se;
dm.p  = 2*(1 - normcdf(abs(dm.DM)));
end
