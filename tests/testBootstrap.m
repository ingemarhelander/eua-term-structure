function tests = testBootstrap
% Tester för referensmetoden bootstrap: bootRateCurve, bootConvYield,
% bootIntegral, bootEval, looOisBoot och looFuturesBoot. Kräver inte AMPL.
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'), ...
        fullfile(fileparts(mfilename('fullpath')), '..', 'config'));
end

function ois = syntheticOis(R)
% OIS-räntor (ekv 3) från en känd sammanlagd ränta R(t). 4Y, 6Y, 8Y och 9Y
% saknas, så att vissa betalningar ligger mellan knutarna.
tenors = {'1W', '1M', '3M', '6M', '9M', '1Y', '18M', '2Y', '3Y', '5Y', '7Y', '10Y'};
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
  D = exp(-bootIntegral(curve, [s.t0; s.tPay]));
  K(i) = (D(1) - D(end)) / sum(s.delta .* D(2:end));
end
end

function testIntegral(tc)
% f = 1 % på [0, 1), 3 % därefter, platt efter sista knuten
curve = struct('knots', [0; 1; 3], 'f', [0.01; 0.03]);
T = [0; 0.5; 1; 2; 3; 4];
verifyEqual(tc, bootIntegral(curve, T), [0; 0.005; 0.01; 0.04; 0.07; 0.10], 'AbsTol', 1e-15);
end

function testEvalMatchesIntegral(tc)
% bootEval ska vara derivatan av bootIntegral: int_0^T bootEval = bootIntegral(T)
ois = syntheticOis(@(t) 0.02*t + 0.01*(t - (1 - exp(-t))));
curve = bootRateCurve(ois);
for T = [0.3, 1, 2.5, 10, 12]                      % 12 > sista knuten: platt
  w = curve.knots(curve.knots > 0 & curve.knots < T);
  I = integral(@(x) reshape(bootEval(curve, x(:)), size(x)), 0, T, ...
               'Waypoints', w, 'AbsTol', 1e-14, 'RelTol', 1e-12);
  verifyEqual(tc, I, bootIntegral(curve, T), 'AbsTol', 1e-12);
end
end

function testFlatCurve(tc)
% Platt kurva ska återskapas exakt, även med negativ ränta (som 2021)
for r = [0.03, -0.005]
  ois = syntheticOis(@(t) r*t);
  curve = bootRateCurve(ois);
  verifyTrue(tc, curve.solved);
  verifyEqual(tc, curve.knots, [0; ois.T]);
  verifyEqual(tc, curve.f, r*ones(numel(ois.K), 1), 'AbsTol', 1e-12);
end
end

function testRepriceOis(tc)
% Alla OIS ska prissättas exakt, även när betalningar ligger mellan knutarna
ois = syntheticOis(@(t) 0.02*t + 0.01*(t - (1 - exp(-t))));
curve = bootRateCurve(ois);
verifyTrue(tc, curve.solved);
verifyEqual(tc, swapRates(curve, ois), ois.K, 'AbsTol', 1e-13);
end

function testOisLeaveOneOut(tc)
% En platt kurva prissätts exakt även utan en av OIS-kontrakten
ois = syntheticOis(@(t) 0.03*t);
e = looOisBoot(ois);
verifyTrue(tc, isnan(e(1)) && isnan(e(end)));
verifyLessThan(tc, max(abs(e(2:end-1))), 1e-12);
end

function testConvYield(tc)
% Alla futures ska prissättas exakt, och en platt f_q ska återskapas
T = [0.1; 0.3; 0.6; 1; 1.5; 2; 3; 4];
S = 80;
R = 0.025*T;
F = S*exp(R + 0.01*T);                          % q = -1 %
curve = bootConvYield(struct('F', F, 'T', T), S, R);
verifyEqual(tc, curve.f, -0.01*ones(size(T)), 'AbsTol', 1e-12);
verifyEqual(tc, S*exp(R - bootIntegral(curve, T)), F, 'RelTol', 1e-12);
end

function testFuturesLeaveOneOut(tc)
% e_j = y_j minus linjär interpolation av y mellan grannarna, y = ln F - R,
% och felen ska inte bero på spotpriset
rng(1);
T = [0.1; 0.3; 0.6; 1; 1.5; 2; 3; 4];
R = 0.025*T + 0.002*T.^2;
day = struct('S', 80, 'fut', struct('F', 80*exp(0.03*T + 0.01*randn(8, 1)), 'T', T));
e = looFuturesBoot(day, R);
y = log(day.fut.F) - R;
j = (2:7)';
w = (T(j+1) - T(j)) ./ (T(j+1) - T(j-1));      % vikt på kontrakt j-1
verifyTrue(tc, isnan(e(1)) && isnan(e(end)));
verifyEqual(tc, e(j), y(j) - (w.*y(j-1) + (1-w).*y(j+1)), 'AbsTol', 1e-13);
day.S = 95;
verifyEqual(tc, looFuturesBoot(day, R), e, 'AbsTol', 1e-13);
end

function testRealData(tc)
% Riktiga dagar: alla OIS ska prissättas exakt och terminsräntorna vara
% rimliga. Kräver data/eua.mat med OIS (skapas av runModel/getData).
par = config();
tc.assumeTrue(isfile(par.cacheFile), 'data/eua.mat saknas, kör runModel först.');
load(par.cacheFile, 'data');
tc.assumeTrue(isfield(data, 'ois'), 'Ingen OIS-data.');
for k = round(linspace(1, numel(data.dates), 20))
  ois = selectDay(data, k, par).ois;
  curve = bootRateCurve(ois);
  verifyTrue(tc, curve.solved, char(data.dates(k)));
  verifyEqual(tc, swapRates(curve, ois), ois.K, 'AbsTol', 1e-12, char(data.dates(k)));
  verifyLessThan(tc, max(abs(curve.f)), 0.1, char(data.dates(k)));
end
end
