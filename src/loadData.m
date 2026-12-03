function data = loadData(fileName)
% LOADDATA Läser in exporten från Refinitiv (Excel) till en struct.
%
% Förväntad Excel-layout (en flik per typ, första kolumnen = datum):
%   'OIS'     : datum | en kolumn per löptid (rubrik t.ex. 1M, 3M, 1Y, ...), mid i %
%   'Futures' : datum | en kolumn per kontrakt (rubrik = RIC), avräkningspris
%   'Spot'    : datum | spotpris (ICE EUA Daily Future)
%   'Expiry'  : RIC   | förfallodag (en rad per futureskontrakt)
% Tom cell = ingen notering den dagen.
%
% Indata:
%   fileName  sökväg till .xlsx
% Utdata:
%   data.dates       K x 1 datenum, stigande (bara datum som finns i alla flikar)
%   data.ois.rate    K x nO, decimalform (t.ex. 0.035)
%   data.ois.tenor   1 x nO cellstr, t.ex. {'1M','3M','1Y',...}
%   data.fut.price   K x nF, NaN om pris saknas
%   data.fut.ric     1 x nF cellstr
%   data.fut.expiry  1 x nF datenum
%   data.spot        K x 1
%
% Återanvänd: loadFromExcel.m i computer-exercises/forwardRates
% (konvertering av Excel-datum, vänder fallande datumordning).

error('Not implemented');
end
