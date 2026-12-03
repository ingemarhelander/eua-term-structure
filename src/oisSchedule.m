function sched = oisSchedule(tradeDate, tenor)
% OISSCHEDULE Betalningsschema för en EUR-OIS (rapport 3.2, 4.1).
%
% Start två bankdagar efter handelsdagen. Löptid <= 1 år: en betalning vid
% förfall. Längre: årliga betalningar. Datum justeras med modified following
% (TARGET2-kalender; busdate/holidays, eller bara vardagar som förenkling).
%
% Indata:
%   tradeDate  datenum
%   tenor      sträng, t.ex. '6M', '5Y'
% Utdata:
%   sched.t0     starttid [år, ACT/365 från handelsdagen]
%   sched.tPay   N x 1 betalningstider [år, ACT/365]
%   sched.delta  N x 1 periodlängder [ACT/360]

error('Not implemented');
end
