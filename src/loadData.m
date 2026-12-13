function data = loadData(futFile, oisFile, oisField, futFields)
% LOADDATA Läser in Workspace-exporten (Excel) till en struct.
%
% futFile (EUA_Market_Data.xlsx):
%   'Futures_YYYY'  ICE EUA-futures (CFI2...), ett block per kontrakt
%   'Spot'          spotpris, blocket 'ECEFDc1' (ICE EUA Daily Future)
%   'QA_Contracts'  förfallodag per RIC (kolumn 'Model date')
% oisFile: €STR-OIS i samma blocklayout på första fliken, ett block per
%   löptid, rubriken (RIC) ska innehålla löptiden (t.ex. EUREST5Y=).
%   Räntor i procent. Utelämnas eller '' -> ingen OIS-data.
% Blocklayout, se readBlocks nedan.
%
% Kontrakt som saknar förfallodag i QA_Contracts och har slutat handlas
% får sista dagen med avräkningspris som förfallodag (sista handelsdag).
% Handelsdagarna styrs av spotserien (och OIS om den finns).
%
% Indata:
%   futFile   sökväg till futures/spot-filen
%   oisFile   sökväg till OIS-filen (valfri)
%   oisField  fältnamn i OIS-blocken, t.ex. 'MID' (valfri, standard 'MID')
%   futFields fler fält i futures-blocken, t.ex. {'ACVOL_UNS', 'BID', 'ASK'}
%             (valfri). Hamnar i data.fut.extra.<fält>, K x nF som price.
% Utdata:
%   data.dates       K x 1 datetime, stigande
%   data.spot        K x 1
%   data.fut.price   K x nF, NaN om pris saknas
%   data.fut.ric     1 x nF cellstr
%   data.fut.expiry  1 x nF datetime
%   data.ois.rate    K x nO, decimalform (bara om oisFile anges)
%   data.ois.tenor   1 x nO cellstr (RIC)

% Spot avgör handelsdagarna
spot = readBlocks(futFile, 'Spot', 'SETTLE');
spot = spot(strcmp({spot.ric}, 'ECEFDc1'));
dates = spot.dates;

% OIS
if nargin >= 2 && ~isempty(oisFile)
  if nargin < 3, oisField = 'MID'; end
  ois = readBlocks(oisFile, 1, oisField);
  rate = alignSeries(ois, dates);
  keep = any(~isnan(rate), 2);                 % dagar med minst en OIS
  dates = dates(keep);
  data.ois.rate  = rate(keep, :) / 100;
  data.ois.tenor = {ois.ric};
end

% Futures från alla flikar Futures_YYYY
sheets = sheetnames(futFile);
fut = [];
for s = sheets(startsWith(sheets, 'Futures_'))'
  fut = [fut, readBlocks(futFile, s, 'SETTLE')]; %#ok<AGROW>
end
[~, iu] = unique({fut.ric}, 'stable');         % samma kontrakt bara en gång
fut = fut(iu);

% Förfallodagar
Q = readcell(futFile, 'Sheet', 'QA_Contracts');
qRic  = Q(2:end, strcmp(Q(1, :), 'RIC'));
qDate = Q(2:end, strcmp(Q(1, :), 'Model date'));
expiry = NaT(1, numel(fut));
for j = 1:numel(fut)
  i = find(strcmp(qRic, fut(j).ric), 1);
  if ~isempty(i) && ischar(qDate{i})
    expiry(j) = datetime(qDate{i}, 'InputFormat', 'yyyy-MM-dd');
  elseif ~isempty(fut(j).dates) && fut(j).dates(end) < dates(end) - 7
    expiry(j) = fut(j).dates(end);             % utgånget: sista avräkningsdag
  end
end

price = alignSeries(fut, dates);
hasPrice = any(~isnan(price), 1);              % har pris under perioden
if any(hasPrice & isnat(expiry))
  warning('loadData:expiry', 'Kontrakt utan förfallodag utesluts: %s', ...
          strjoin({fut(hasPrice & isnat(expiry)).ric}, ', '));
end
keep = hasPrice & ~isnat(expiry);

data.dates = dates;
data.spot = alignSeries(spot, dates);
data.fut.price  = price(:, keep);
data.fut.ric    = {fut(keep).ric};
data.fut.expiry = expiry(keep);

% Fler futuresfält (volym, bud/sälj), samma rader och kolumner som price
if nargin >= 4 && ~isempty(futFields)
  for f = cellstr(futFields)
    ext = [];
    for s = sheets(startsWith(sheets, 'Futures_'))'
      ext = [ext, readBlocks(futFile, s, f{1})]; %#ok<AGROW>
    end
    [tf, loc] = ismember(data.fut.ric, {ext.ric});   % första förekomsten
    X = nan(numel(dates), numel(data.fut.ric));
    X(:, tf) = alignSeries(ext(loc(tf)), dates);
    data.fut.extra.(matlab.lang.makeValidName(f{1})) = X;
  end
end
data = orderfields(data);
end

function s = readBlocks(file, sheet, field)
% Läser en flik i Workspace-layout: rad 1 = RIC i första kolumnen av varje
% block, rad 2 = fältnamn, därefter datum i blockets första kolumn och
% värden under respektive fält. Felmeddelanden och tomma celler hoppas över.
C = readcell(file, 'Sheet', sheet);
starts = [find(cellfun(@ischar, C(1, :))), size(C, 2) + 1];
s = struct('ric', {}, 'dates', {}, 'values', {});
for b = 1:numel(starts) - 1
  c = starts(b);
  v = c - 1 + find(strcmp(C(2, c:starts(b+1)-1), field), 1);
  if isempty(v), continue; end
  d = C(3:end, c);
  x = C(3:end, v);
  ok = cellfun(@isdatetime, d) & cellfun(@isnumeric, x);
  [dates, o] = unique([d{ok}]');               % stigande datum (vänder fallande ordning)
  x = [x{ok}]';
  s(end+1) = struct('ric', C{1, c}, 'dates', dates, 'values', x(o)); %#ok<AGROW>
end
end

function X = alignSeries(s, dates)
% Lägger serierna i en matris med en rad per datum i dates (NaN om saknas)
X = nan(numel(dates), numel(s));
for j = 1:numel(s)
  if isempty(s(j).dates), continue; end        % blocket saknar giltiga värden
  [tf, loc] = ismember(s(j).dates, dates);
  X(loc(tf), j) = s(j).values(tf);
end
end
