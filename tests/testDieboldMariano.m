function tests = testDieboldMariano
% Tester för utvärderingen (issue #10, rapport ekv 24-25): dmLossDiff och
% dieboldMariano.
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
end

function testLossDiffBanding(tc)
% 3 dagar, 4 kontrakt, löptider i tre band ([0,1), [1,3), [3,5)). Kontrakt 1
% saknar leave-one-out-fel (NaN) dag 2, kontrakt 2 saknar det dag 3 (som
% för första/sista kontraktet i looFutures).
T    = [0.5 1.5 2.5 4];
errA = [0.01 0.02 0.03 0.04;
        NaN  0.02 0.03 0.04;
        0.01 NaN  0.03 0.04];
errB = [0.00 0.01 0.02 0.03;
        NaN  0.01 0.02 0.03;
        0.00 0.01 0.02 0.03];
d = dmLossDiff(errA, errB, T, [0 1 3 5]);

verifyEqual(tc, size(d), [3 3]);
verifyEqual(tc, d(:, 1), [1e-4; NaN; 1e-4], 'AbsTol', 1e-12);          % band 1: kontrakt 1
verifyEqual(tc, d(:, 2), [4e-4; 4e-4; 5e-4], 'AbsTol', 1e-12);         % band 2: kontrakt 2-3
verifyEqual(tc, d(:, 3), [7e-4; 7e-4; 7e-4], 'AbsTol', 1e-12);         % band 3: kontrakt 4

dAll = dmLossDiff(errA, errB, T, [0 inf]);                            % alla kontrakt
verifyEqual(tc, dAll, [4e-4; 5e-4; 13e-4/3], 'AbsTol', 1e-12);
end

function testExactConstant(tc)
% Konstant, brusfri förlustdifferens: variansen är (bortsett från
% flyttalsavrundning) 0, så DM blir extremt stor och maximalt signifikant,
% i stället för division med 0/0.
dm = dieboldMariano(5e-4 * ones(50, 1));
verifyEqual(tc, dm.n, 50);
verifyEqual(tc, dm.dBar, 5e-4, 'AbsTol', 1e-15);
verifyGreaterThan(tc, abs(dm.DM), 1e6);
verifyEqual(tc, dm.p, 0);
end

function testZeroVarianceZeroMean(tc)
% Identiska metoder (d = 0 överallt): 0/0, odefinierat men inte en krasch
dm = dieboldMariano(zeros(20, 1));
verifyEqual(tc, dm.dBar, 0);
verifyTrue(tc, isnan(dm.DM));
verifyTrue(tc, isnan(dm.p));
end

function testLagRule(tc)
% Newey-West (1994)-tumregeln beror bara på antalet dagar, inte på värdena
verifyEqual(tc, dieboldMariano(ones(100, 1)).lag, 4);
verifyEqual(tc, dieboldMariano(ones(1, 1)*0 + [1; 2]).lag, floor(4*(2/100)^(2/9)));
end

function testTooFewObservations(tc)
% Färre än 2 dagar (t.ex. ett band som bara förekommer en dag i perioden)
dm = dieboldMariano(1);
verifyEqual(tc, dm.n, 1);
verifyTrue(tc, isnan(dm.DM));
dm = dieboldMariano([NaN; NaN; 0.01]);
verifyEqual(tc, dm.n, 1);
end

function testNeweyWestExceedsNaiveUnderAutocorrelation(tc)
% Positivt autokorrelerad förlustdifferens: Newey-West-variansen (som
% tar hänsyn till autokorrelationen) ska vara större än om dagarna
% felaktigt antas oberoende, så att man inte blir för säker på skillnaden.
rng(1);
n = 2000; phi = 0.7;
d = zeros(n, 1);
for t = 2:n, d(t) = phi*d(t-1) + randn; end
dm = dieboldMariano(d);
naiveSe = std(d) / sqrt(n);
verifyGreaterThan(tc, dm.se, naiveSe);
end

function testSignDetectsBetterMethod(tc)
% Metod A klart bättre (mindre fel) än B ska ge negativ, signifikant DM
rng(2);
n = 300;
eA = 1e-4 * randn(n, 1);
eB = 5e-3 * randn(n, 1);           % B har mycket större fel
T = 1; errA = eA; errB = eB;       % ett "kontrakt", ett band
d = dmLossDiff(errA, errB, T, [0 inf]);
dm = dieboldMariano(d);
verifyLessThan(tc, dm.dBar, 0);
verifyLessThan(tc, dm.p, 0.01);
end
