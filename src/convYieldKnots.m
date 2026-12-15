function knots = convYieldKnots(day, par)
% CONVYIELDKNOTS Knutar för convenience yield-kurvan f_q, enligt par.knotsQ.
%   'futures': 0 och varje futures förfall (en knut per kontrakt)
%   'ois':     samma knutar som räntekurvan f_r (0 och OIS-förfallen), plus
%              sista futures förfall om det ligger efter sista OIS. Knutarna
%              beror då inte på vilka futures som finns.
% Saknas par.knotsQ eller OIS-data används 'futures'.
%
% Indata:
%   day   från selectDay (använder fut.T och ois.T)
%   par   använder knotsQ
% Utdata:
%   knots  stigande kolumnvektor, knots(1) = 0

T = day.fut.T(:);
if isfield(par, 'knotsQ') && strcmp(par.knotsQ, 'ois') && isfield(day, 'ois')
  knots = [0; day.ois.T(:)];
  if T(end) > knots(end), knots = [knots; T(end)]; end
else
  knots = [0; T];
end
end
