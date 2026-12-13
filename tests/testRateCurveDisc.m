function tests = testRateCurveDisc
% Tester för den diskretiserade räntekurvan: fitRateCurveDisc, discIntegral,
% discEval och looOisDisc. Kräver AMPL (kör scripts/setup.m en gång),
% annars hoppas AMPL-testerna över.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'), ...
        fullfile(fileparts(mfilename('fullpath')), '..', 'config'));
tc.TestData.par = struct('lambdaRDisc', 1e10, 'oisBands', [1 5], ...
                         'oisWeights', [1 1 1], 'gR', []);
amplPath = config().amplPath;
tc.TestData.ampl = [];
if ~isempty(amplPath), tc.TestData.ampl = discAmplInit(amplPath); end
end

function ois = syntheticOis(R)
% OIS-räntor (ekv 3) från en känd sammanlagd ränta R(t)
tenors = {'1W', '1M', '3M', '6M', '1Y', '18M', '2Y', '3Y', '5Y', '7Y', '10Y'};
sched = cellfun(@(x) oisSchedule(datetime(2026, 12, 4), x), tenors);
K = arrayfun(@(s) (exp(-R(s.t0)) - exp(-R(s.tPay(end)))) / ...
                  sum(s.delta .* exp(-R(s.tPay))), sched);
ois = struct('K', K(:), 'T', arrayfun(@(s) s.tPay(end), sched)', 'sched', sched');
end

function K = swapRates(curve, ois)
% Kurvans swapräntor enligt ekv 15
K = zeros(size(ois.K));
for i = 1:numel(K)
  s = ois.sched(i);
  D = exp(-discIntegral(curve, [s.t0; s.tPay]));
  K(i) = (D(1) - D(end)) / sum(s.delta .* D(2:end));
end
end

function testIntegralAndEval(tc)
% Styckvis konstant per dag, platt efter sista dagen, discEval ger f per dag
dt = 1/365;
curve = struct('f', [0.01; 0.02; 0.04], 'dt', dt);
T = [0; 0.5; 1; 2.5; 3; 5] * dt;
verifyEqual(tc, discIntegral(curve, T), dt * [0; 0.005; 0.01; 0.05; 0.07; 0.15], 'AbsTol', 1e-15);
verifyEqual(tc, discEval(curve, T), [0.01; 0.01; 0.02; 0.04; 0.04; 0.04]);
% Hela dagar uttryckta i år (n/365) ska hamna rätt trots avrundning
T = (1:3)' / 365;
verifyEqual(tc, discIntegral(curve, T), dt * cumsum(curve.f), 'AbsTol', 1e-15);
end

function testFlatCurve(tc)
% Platt kurva 3 % ska återskapas (ingen krökning behövs)
tc.assumeNotEmpty(tc.TestData.ampl, 'AMPL saknas.');
ois = syntheticOis(@(t) 0.03*t);
[curve, z] = fitRateCurveDisc(ois, tc.TestData.par, [], tc.TestData.ampl);
verifyTrue(tc, curve.solved);
verifyEqual(tc, numel(curve.f), round(ois.T(end) * 365));
verifyEqual(tc, curve.f, 0.03 * ones(size(curve.f)), 'AbsTol', 1e-6);
verifyLessThan(tc, max(abs(z)), 1e-8);
end

function testRepriceAndStart(tc)
% Med stor straffvikt prissätts alla OIS nästan exakt, och lösningen är
% densamma från platt start och från en annan start (problemet är inte konvext)
tc.assumeNotEmpty(tc.TestData.ampl, 'AMPL saknas.');
ois = syntheticOis(@(t) 0.02*t + 0.01*(t - (1 - exp(-t))));
par = tc.TestData.par;
[c1, z] = fitRateCurveDisc(ois, par, [], tc.TestData.ampl);
verifyTrue(tc, c1.solved);
verifyEqual(tc, swapRates(c1, ois), ois.K - z, 'AbsTol', 1e-10);   % z definieras av ekv 16
verifyLessThan(tc, max(abs(z)), 1e-6);
c2 = fitRateCurveDisc(ois, par, 0.08 * ones(1000, 1), tc.TestData.ampl);
verifyEqual(tc, c2.f, c1.f, 'AbsTol', 1e-6);
end

function testLeaveOneOut(tc)
tc.assumeNotEmpty(tc.TestData.ampl, 'AMPL saknas.');
ois = syntheticOis(@(t) 0.03*t);
e = looOisDisc(ois, tc.TestData.par, tc.TestData.ampl);
verifyTrue(tc, isnan(e(1)) && isnan(e(end)));
verifyLessThan(tc, max(abs(e(2:end-1))), 1e-7);
end

function d = syntheticFutures()
% Sann kurva f_q(tau) = 0.01 + 0.002*tau (rät linje, ingen krökning),
% R(T) = 0.025*T och spotfel zS = 0.005, förfall i hela dagar
T = round([0.1; 0.3; 0.6; 1; 1.5; 2; 3; 4] * 365) / 365;
S = 80;
d.R = 0.025*T;
Q = 0.01*T + 0.001*T.^2;
d.zS = 0.005;
d.day = struct('S', S, 'fut', struct('F', S*exp(d.zS + d.R - Q), 'T', T));
d.par = struct('lambdaQDisc', 1e10, 'lambdaSDisc', 1e-8, 'gQ', []);
end

function testConvYieldRecover(tc)
% Rät linje i f och zS ska återskapas när futuresfelen straffas hårt.
% Kurvan är styckvis konstant per dag, så f_s = medelvärdet över dag s.
d = syntheticFutures();
[curve, z, zS] = fitConvYieldDisc(d.day.fut, d.day.S, d.R, d.par);
s = (0:numel(curve.f)-1)';
verifyEqual(tc, curve.f, 0.01 + 0.002*(s + 0.5)/365, 'AbsTol', 1e-7);
verifyEqual(tc, zS, d.zS, 'AbsTol', 1e-7);
verifyLessThan(tc, max(abs(z)), 1e-8);
end

function testConvYieldSpotPenalty(tc)
% Stort straff på zS ska ge zS nära 0 och i stället fel i futures
d = syntheticFutures();
par = d.par; par.lambdaSDisc = 1e12; par.lambdaQDisc = 1e4;
[~, z, zS] = fitConvYieldDisc(d.day.fut, d.day.S, d.R, par);
verifyLessThan(tc, abs(zS), 1e-4);
verifyGreaterThan(tc, max(abs(z)), 1e-5);
end

function testFuturesLeaveOneOut(tc)
% Rät linje: varje utelämnat kontrakt prissätts exakt
d = syntheticFutures();
e = looFuturesDisc(d.day, d.R, d.par);
verifyTrue(tc, isnan(e(1)) && isnan(e(end)));
verifyLessThan(tc, max(abs(e(2:end-1))), 1e-7);
end

function testConvYieldWeights(tc)
% Vikter på futuresfelen som i splinen: lika vikter = utan vikter, och
% samma vikter (fut.w eller par.futWeights) ger samma lösning. Ett kontrakt
% med större vikt får mindre fel.
d = syntheticFutures();
par = d.par; par.lambdaQDisc = 1e3; par.lambdaSDisc = 1e6;
fut = d.day.fut;
fut.F = fut.F .* exp(1e-3 * [1; -1; 2; -2; 1; -1; 2; -1]);   % brus i priserna
fut.isDec = logical([0 1 0 0 1 0 1 1]');
[c0, z0] = fitConvYieldDisc(fut, d.day.S, d.R, par);
f1 = fut; f1.w = ones(8, 1);
[c1, z1] = fitConvYieldDisc(f1, d.day.S, d.R, par);
verifyEqual(tc, c1.f, c0.f, 'AbsTol', 1e-12);
verifyEqual(tc, z1, z0, 'AbsTol', 1e-12);
p2 = par; p2.futWeights = @(f) f.T(:) .* (f.isDec(:) + 0.5*~f.isDec(:));
[c2, z2] = fitConvYieldDisc(fut, d.day.S, d.R, p2);
f3 = fut; f3.w = futWeights(fut, p2);
[c3, z3] = fitConvYieldDisc(f3, d.day.S, d.R, par);
verifyEqual(tc, c3.f, c2.f, 'AbsTol', 1e-12);
verifyEqual(tc, z3, z2, 'AbsTol', 1e-12);
f4 = fut; f4.w = ones(8, 1); f4.w(3) = 100;
[~, z4] = fitConvYieldDisc(f4, d.day.S, d.R, par);
verifyLessThan(tc, abs(z4(3)), abs(z1(3)));
end

function testFuturesLeaveOneOutWeights(tc)
% Med vikter ska looFuturesDisc ge samma fel som en manuell
% leave-one-out med dagens vikter behållna för de kvarvarande kontrakten
d = syntheticFutures();
par = d.par; par.lambdaQDisc = 1e3; par.lambdaSDisc = 1e6;
par.futWeights = @(f) f.T(:) .* (f.isDec(:) + 0.5*~f.isDec(:));
day = d.day;
day.fut.F = day.fut.F .* exp(1e-3 * [1; -1; 2; -2; 1; -1; 2; -1]);
day.fut.isDec = logical([0 1 0 0 1 0 1 1]');
e = looFuturesDisc(day, d.R, par);
w = futWeights(day.fut, par);
j = 4; keep = [1:j-1, j+1:8];
fut = struct('F', day.fut.F(keep), 'T', day.fut.T(keep), 'w', w(keep));
[curve, ~, zS] = fitConvYieldDisc(fut, day.S, d.R(keep), par);
eJ = log(day.fut.F(j)) - (log(day.S) + zS + d.R(j) - discIntegral(curve, day.fut.T(j)));
verifyEqual(tc, e(j), eJ, 'AbsTol', 1e-12);
end
