function dm = dieboldMariano(d, L)
% DIEBOLDMARIANO Diebold-Mariano-test för förlustdifferens (rapport ekv 24).
%
% Testar H0: E[d_t] = 0, dvs att två metoder (A och B) har samma
% förväntade förlust. d_t är förlustdifferensen (metod A - metod B) för
% dag t, t.ex. ett medelkvadratfel över kontrakten den dagen (se
% dmLossDiff). Variansen av medelvärdet skattas med Newey-West (Bartlett-
% kärna, bandbredd enligt Newey & West 1994, ekv 24) för att hantera
% autokorrelation mellan dagar. Dagar utan observationer (NaN, t.ex. ett
% löptidsband som saknade kontrakt den dagen) tas bort innan variansen
% räknas, och autokovariansen räknas som om de kvarvarande dagarna låg
% direkt efter varandra.
%
% Indata:
%   d        T x 1 förlustdifferens per dag
%   L        antal lags i Newey-West (valfri). Utelämnas eller [] ->
%            tumregeln floor(4*(n/100)^(2/9)) (Newey & West 1994)
% Utdata:
%   dm.n      antal dagar som ingår
%   dm.dBar   medelvärde
%   dm.lag    antal lags i Newey-West
%   dm.se     Newey-West-standardfel för dm.dBar
%   dm.DM     teststatistika, dm.dBar / dm.se
%   dm.alpha  P(A bättre än B) = F_N(-DM) (Blomvall 2021, teorem 1.1):
%             nära 1 om A har lägre förlust, nära 0 om B har lägre förlust
%   dm.p      p-värde, tvåsidigt H0: E[d_t] = 0

d = d(~isnan(d));
n = numel(d);
dm.n = n;
if n < 2
  dm.dBar = NaN; dm.lag = NaN; dm.se = NaN; dm.DM = NaN; dm.alpha = NaN; dm.p = NaN;
  return;
end

dm.dBar = mean(d);
if nargin < 2 || isempty(L)
  dm.lag = max(0, floor(4*(n/100)^(2/9)));  % Newey-West (1994) tumregel
else
  dm.lag = min(L, n - 1);                   % fler lags än n - 1 går inte att skatta
end
x = d - dm.dBar;
v = sum(x.^2) / n;                          % gamma_0 (ekv 24: delat med n, inte n - l)
for l = 1:dm.lag
  w = 1 - l/(dm.lag + 1);                   % Bartlett-kärna
  gammaL = sum(x(1+l:end) .* x(1:end-l)) / n;
  v = v + 2*w*gammaL;
end
dm.se = sqrt(v/n);
dm.DM = dm.dBar / dm.se;
dm.alpha = 0.5*erfc(dm.DM/sqrt(2));         % F_N(-DM), ingen Statistics Toolbox
dm.p = erfc(abs(dm.DM)/sqrt(2));
end
