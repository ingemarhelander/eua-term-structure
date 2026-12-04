function sched = oisSchedule(tradeDate, tenor)
% OISSCHEDULE Betalningsschema för en EUR-OIS (rapport 3.2, 4.1).
%
% Start två bankdagar efter handelsdagen. Löptid <= 1 år: en betalning vid
% förfall. Längre: årliga betalningar räknat bakåt från förfall (18M ger
% betalning efter 6M och 18M). Datum justeras med modified following.
% Bankdagar enligt TARGET2: inte helg, 1 jan, långfredag, annandag påsk,
% 1 maj, 25 eller 26 dec.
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
  while isHoliday(start), start = start + 1; end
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
% Nästa bankdag, men föregående bankdag om månaden då byts
for i = 1:numel(d)
  a = d(i);
  while isHoliday(a), a = a + 1; end
  if month(a) ~= month(d(i))
    a = d(i);
    while isHoliday(a), a = a - 1; end
  end
  d(i) = a;
end
end

function h = isHoliday(d)
% Helg eller TARGET2-helgdag
e = easterSunday(year(d));
h = ismember(weekday(d), [1 7]) ...                       % söndag = 1, lördag = 7
    || (month(d) == 1 && day(d) == 1) || (month(d) == 5 && day(d) == 1) ...
    || (month(d) == 12 && ismember(day(d), [25 26])) ...
    || d == e - 2 || d == e + 1;                          % långfredag, annandag påsk
end

function e = easterSunday(y)
% Påskdagen (gregoriansk kalender, Meeus/Jones/Butcher)
a = mod(y, 19); b = floor(y/100); c = mod(y, 100);
f = floor((b + 8)/25); g = floor((b - f + 1)/3);
h = mod(19*a + b - floor(b/4) - g + 15, 30);
L = mod(32 + 2*mod(b, 4) + 2*floor(c/4) - h - mod(c, 4), 7);
m = floor((a + 11*h + 22*L)/451);
n = h + L - 7*m + 114;
e = datetime(y, floor(n/31), mod(n, 31) + 1);
end
