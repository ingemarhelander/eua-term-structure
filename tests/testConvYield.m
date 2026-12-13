function tests = testConvYield
% Tester för fitConvYield och looFutures på syntetiska priser.
% Sann kurva: f_q(tau) = 0.01 + 0.002*tau (rät linje, ingen krökning),
% R(T) = 0.025*T och spotfel zS = 0.005. Då ska skattningen återskapa
% kurvan och zS exakt när futuresfelen straffas hårt och zS nästan inte alls.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
T = [0.1; 0.3; 0.6; 1; 1.5; 2; 3; 4];
S = 80;
R = 0.025*T;
Q = 0.01*T + 0.001*T.^2;
zS = 0.005;
tc.TestData.day = struct('S', S, 'fut', struct('F', S*exp(zS + R - Q), 'T', T));
tc.TestData.R = R;
tc.TestData.zS = zS;
tc.TestData.par = struct('lambdaQ', 1e10, 'lambdaS', 1e-8, 'gQ', []);
end

function testRecoverCurve(tc)
d = tc.TestData;
[curve, z, zS] = fitConvYield(d.day.fut, d.day.S, d.R, d.par);
tau = linspace(0, 4, 50)';
verifyEqual(tc, splineEval(curve.sp, curve.xi, tau), 0.01 + 0.002*tau, 'AbsTol', 1e-7);
verifyEqual(tc, zS, d.zS, 'AbsTol', 1e-7);
verifyLessThan(tc, max(abs(z)), 1e-8);
end

function testSpotErrorPenalty(tc)
% Stort straff på zS ska ge zS nära 0 och i stället fel i futures
d = tc.TestData;
par = d.par; par.lambdaS = 1e12; par.lambdaQ = 1e4;
[~, z, zS] = fitConvYield(d.day.fut, d.day.S, d.R, par);
verifyLessThan(tc, abs(zS), 1e-4);
verifyGreaterThan(tc, max(abs(z)), 1e-5);
end

function testLeaveOneOut(tc)
% En rät linje kan prissättas exakt även utan ett av kontrakten
d = tc.TestData;
e = looFutures(d.day, d.R, d.par);
verifyTrue(tc, isnan(e(1)) && isnan(e(end)));
verifyLessThan(tc, max(abs(e(2:end-1))), 1e-7);
end

function testOisKnots(tc)
% Med knutar från OIS (inte vid futures förfall) ska den räta linjen
% fortfarande återskapas, och leave-one-out ska behålla samma knutar.
% Sista OIS (3 år) ligger före sista futures (4 år) -> knut läggs till i 4.
d = tc.TestData;
day = d.day;
day.ois = struct('T', [0.02; 0.5; 1; 2; 3]);
par = d.par; par.knotsQ = 'ois';
knots = convYieldKnots(day, par);
verifyEqual(tc, knots, [0; 0.02; 0.5; 1; 2; 3; 4]);
[curve, ~, zS] = fitConvYield(day.fut, day.S, d.R, par, knots);
tau = linspace(0, 4, 50)';
verifyEqual(tc, splineEval(curve.sp, curve.xi, tau), 0.01 + 0.002*tau, 'AbsTol', 1e-7);
verifyEqual(tc, zS, d.zS, 'AbsTol', 1e-7);
e = looFutures(day, d.R, par);
verifyLessThan(tc, max(abs(e(2:end-1))), 1e-7);
end
