function tests = testRateCurve
% Tester för fitRateCurve och looOis på syntetiska OIS-räntor.
% Kräver AMPL (kör scripts/setup.m en gång), annars hoppas testerna över.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'), ...
        fullfile(fileparts(mfilename('fullpath')), '..', 'config'));
amplPath = config().amplPath;
tc.assumeNotEmpty(amplPath, 'AMPL saknas (kör scripts/setup.m), hoppar över AMPL-tester.');
tc.TestData.ampl = amplInit(amplPath);
tc.TestData.par = struct('lambdaR', 1e10, 'oisBands', [1 5], ...
                         'oisWeights', [1 1 1], 'gR', []);
end

function ois = syntheticOis(R)
% OIS-räntor (ekv 3) från en känd sammanlagd ränta R(t)
tenors = {'1M', '3M', '6M', '1Y', '2Y', '3Y', '5Y', '7Y', '10Y'};
sched = cellfun(@(x) oisSchedule(datetime(2026, 12, 4), x), tenors);
K = arrayfun(@(s) (exp(-R(s.t0)) - exp(-R(s.tPay(end)))) / ...
                  sum(s.delta .* exp(-R(s.tPay))), sched);
ois = struct('K', K(:), 'T', arrayfun(@(s) s.tPay(end), sched)', 'sched', sched');
end

function testFlatCurve(tc)
% Platt kurva 3 % ska återskapas exakt (ingen krökning behövs)
ois = syntheticOis(@(t) 0.03*t);
[curve, z] = fitRateCurve(ois, tc.TestData.par, [], tc.TestData.ampl);
verifyEqual(tc, splineEval(curve.sp, curve.xi, linspace(0, 10, 50)'), ...
            0.03*ones(50, 1), 'AbsTol', 1e-6);
verifyLessThan(tc, max(abs(z)), 1e-8);
end

function testStartValue(tc)
% Problemet är inte konvext: samma lösning från platt start och från en
% annan start (handledarens kommentar 4.3)
ois = syntheticOis(@(t) 0.02*t + 0.01*(t - (1 - exp(-t))));
par = tc.TestData.par; par.lambdaR = 1e6;
c1 = fitRateCurve(ois, par, [], tc.TestData.ampl);
xi0 = kron(ones(numel(ois.K), 1), [0.08; -0.01; 0; 0]);
c2 = fitRateCurve(ois, par, xi0, tc.TestData.ampl);
verifyEqual(tc, c2.xi, c1.xi, 'AbsTol', 1e-6);
end

function testLeaveOneOut(tc)
ois = syntheticOis(@(t) 0.03*t);
e = looOis(ois, tc.TestData.par, tc.TestData.ampl);
verifyTrue(tc, isnan(e(1)) && isnan(e(end)));
verifyLessThan(tc, max(abs(e(2:end-1))), 1e-7);
end

function testStartValueRealData(tc)
% Riktiga dagar: föregående dags kurva och platt kurva som startvärde ska
% ge samma kurva (kommentar 4.3). Kräver data/eua.mat med OIS.
par = config();
tc.assumeTrue(isfile(par.cacheFile), 'data/eua.mat saknas, kör runModel först.');
load(par.cacheFile, 'data');
tc.assumeTrue(isfield(data, 'ois'), 'Ingen OIS-data.');
tau = linspace(0, 10, 200)';
for k = round(linspace(2, numel(data.dates), 10))
  prev = fitRateCurve(selectDay(data, k-1, par).ois, par, [], tc.TestData.ampl);
  ois = selectDay(data, k, par).ois;
  c1 = fitRateCurve(ois, par, prev.xi, tc.TestData.ampl);
  c2 = fitRateCurve(ois, par, [], tc.TestData.ampl);
  verifyEqual(tc, splineEval(c1.sp, c1.xi, tau), splineEval(c2.sp, c2.xi, tau), ...
              'AbsTol', 1e-6, char(data.dates(k)));
end
end
