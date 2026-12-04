function tests = testLoadData
% Rimlighetskontroll av loadData och selectDay på riktig data (tar några minuter).
% Hoppas över om data/EUA_Market_Data.xlsx saknas.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(fullfile(root, 'src'));
file = fullfile(root, 'data', 'EUA_Market_Data.xlsx');
tc.assumeTrue(isfile(file), 'Datafilen saknas, hoppar över.');
tc.TestData.data = loadData(file);
end

function testStructure(tc)
d = tc.TestData.data;
verifyTrue(tc, issorted(d.dates) && numel(unique(d.dates)) == numel(d.dates));
verifyFalse(tc, any(isnan(d.spot)));
verifyEqual(tc, size(d.fut.price, 2), numel(d.fut.expiry));
verifyTrue(tc, all(d.fut.price(:) > 0 | isnan(d.fut.price(:))));
verifyGreaterThan(tc, numel(d.dates), 1000);
end

function testDays(tc)
% Varje dag ska ha flera kontrakt, stigande löptider och ett rimligt pris
d = tc.TestData.data;
par.minT = 1/12;
for k = round(linspace(1, numel(d.dates), 20))
  day = selectDay(d, k, par);
  verifyGreaterThanOrEqual(tc, numel(day.fut.T), 5);
  verifyTrue(tc, all(diff(day.fut.T) > 0) && day.fut.T(1) >= par.minT);
  verifyLessThan(tc, max(abs(log(day.fut.F / day.S))), 0.5);
end
end
