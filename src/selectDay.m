function day = selectDay(data, k, par)
% SELECTDAY Plockar ut och rensar instrumenten för handelsdag k.
%
% Rensning (rapport 4.1): ta bort kontrakt utan pris och futures med
% T < par.minT. Löptid T i år, ACT/365 från handelsdagen.
% Anropar oisSchedule för varje OIS.
%
% Indata:
%   data   struct från loadData
%   k      index i data.dates
%   par    inställningar (använder par.minT)
% Utdata:
%   day.date        datenum
%   day.S           spotpris
%   day.ois.K       nO x 1 noterade OIS-räntor (decimalform)
%   day.ois.T       nO x 1 löptid [år]
%   day.ois.sched   nO x 1 struct-array från oisSchedule (t0, tPay, delta)
%   day.ois.idx     nO x 1 kolumnindex i data.ois
%   day.fut.F       nq x 1 avräkningspriser
%   day.fut.T       nq x 1 löptid [år], stigande
%   day.fut.idx     nq x 1 kolumnindex i data.fut

error('Not implemented');
end
