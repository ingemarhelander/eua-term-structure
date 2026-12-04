function sched = oisSchedule(tradeDate, tenor)
% OISSCHEDULE Betalningsschema för en EUR-OIS (rapport 3.2, 4.1).
%
% Start två bankdagar efter handelsdagen. Löptid <= 1 år: en betalning vid
% förfall. Längre: årliga betalningar räknat bakåt från förfall (18M ger
% betalning efter 6M och 18M). Datum justeras med modified following.
% Förenkling: bara helger räknas som helgdagar (ingen TARGET2-kalender).
%
% Indata:
%   tradeDate  datetime
%   tenor      sträng som innehåller löptiden, t.ex. '6M', '5Y' eller 'EUREST5Y='
% Utdata:
%   sched.t0     starttid [år, ACT/365 från handelsdagen]
%   sched.tPay   N x 1 betalningstider [år, ACT/365]
%   sched.delta  N x 1 periodlängder [ACT/360]

tok = regexp(tenor, '(\d+)([WMY])', 'tokens', 'once');
if isempty(tok)
  error('oisSchedule:tenor', 'Kan inte tolka löptiden i "%s".', tenor);
end
n = str2double(tok{1});

start = tradeDate;
for i = 1:2                                    % två bankdagar
  start = start + 1;
  while isWeekend(start), start = start + 1; end
end

switch tok{2}
  case 'W', pay = start + 7*n;
  case 'M', months = n;
  case 'Y', months = 12*n;
end
if tok{2} ~= 'W'
  m = flip(months:-12:1)';                     % årliga betalningar bakåt från förfall
  pay = start + calmonths(m);
end
pay = modFollowing(pay);

sched.t0    = days(start - tradeDate) / 365;
sched.tPay  = days(pay - tradeDate) / 365;
sched.delta = days(diff([start; pay])) / 360;
end

function d = modFollowing(d)
% Nästa vardag, men föregående vardag om månaden då byts
for i = 1:numel(d)
  a = d(i);
  while isWeekend(a), a = a + 1; end
  if month(a) ~= month(d(i))
    a = d(i);
    while isWeekend(a), a = a - 1; end
  end
  d(i) = a;
end
end

function w = isWeekend(d)
w = ismember(weekday(d), [1 7]);               % söndag = 1, lördag = 7
end
