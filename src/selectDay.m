function day = selectDay(data, k, par)
% SELECTDAY Plockar ut och rensar instrumenten för handelsdag k.
%
% Rensning (rapport 4.1): ta bort kontrakt utan pris och futures med
% T < par.minT. Löptid T i år, ACT/365 från handelsdagen.
% Anropar oisSchedule för varje OIS (om data.ois finns).
%
% Indata:
%   data   struct från loadData
%   k      index i data.dates
%   par    inställningar (använder par.minT)
% Utdata:
%   day.date        datetime
%   day.S           spotpris
%   day.fut.F       nq x 1 avräkningspriser
%   day.fut.T       nq x 1 löptid [år], stigande
%   day.fut.idx     nq x 1 kolumnindex i data.fut
%   day.fut.isDec   nq x 1 true för decemberkontrakt
%   day.ois.K       nO x 1 noterade OIS-räntor (decimalform)
%   day.ois.T       nO x 1 löptid = sista betalningen [år], stigande
%   day.ois.sched   nO x 1 struct-array från oisSchedule (t0, tPay, delta)
%   day.ois.idx     nO x 1 kolumnindex i data.ois

day.date = data.dates(k);
day.S = data.spot(k);

% Futures
F = data.fut.price(k, :);
T = days(data.fut.expiry - day.date) / 365;
idx = find(~isnan(F) & F > 0 & T >= par.minT);
[~, o] = sort(T(idx));
idx = idx(o)';
day.fut = struct('F', F(idx)', 'T', T(idx)', 'idx', idx, ...
                 'isDec', month(data.fut.expiry(idx)) == 12);

% OIS
if isfield(data, 'ois')
  idx = find(~isnan(data.ois.rate(k, :)));
  sched = arrayfun(@(i) oisSchedule(day.date, data.ois.tenor{i}), idx);
  T = arrayfun(@(s) s.tPay(end), sched);
  [T, o] = unique(T);                          % sortera, ta bort dubbla löptider
  idx = idx(o)';
  day.ois = struct('K', data.ois.rate(k, idx)', 'T', T(:), 'idx', idx);
  day.ois.sched = sched(o)';
end
end
