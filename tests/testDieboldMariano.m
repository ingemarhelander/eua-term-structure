function tests = testDieboldMariano
% Tester för utvärderingen (issue #10, rapport 3.7, ekv 24): dmLossDiff
% och dieboldMariano.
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
% flyttalsavrundning) 0, så DM blir extremt stor, och alpha/p mättas vid
% 0 eller 1 (beroende på tecknet) i stället för division med 0/0.
dm = dieboldMariano(5e-4 * ones(50, 1));          % A sämre (dBar > 0)
verifyEqual(tc, dm.n, 50);
verifyEqual(tc, dm.dBar, 5e-4, 'AbsTol', 1e-15);
verifyGreaterThan(tc, abs(dm.DM), 1e6);
verifyEqual(tc, dm.alpha, 0);
verifyEqual(tc, dm.p, 0);

dm2 = dieboldMariano(-5e-4 * ones(50, 1));        % A bättre (dBar < 0)
verifyEqual(tc, dm2.alpha, 1);
verifyEqual(tc, dm2.p, 0);
end

function testZeroVarianceZeroMean(tc)
% Identiska metoder (d = 0 överallt): 0/0, odefinierat men inte en krasch
dm = dieboldMariano(zeros(20, 1));
verifyEqual(tc, dm.dBar, 0);
verifyTrue(tc, isnan(dm.DM));
verifyTrue(tc, isnan(dm.alpha));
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

function testFormulaByHand(tc)
% Räknar ekv (24) för hand på d = [1;3;2;5;4;6], n = 6:
%   lag L = floor(4*(6/100)^(2/9)) = 2
%   dBar = 21/6 = 3.5, x = d - dBar = [-2.5 -0.5 -1.5 1.5 0.5 2.5]
%   gamma_0 = sum(x.^2)/6     = 17.5/6  = 35/12
%   gamma_1 = sum(x(2:6).*x(1:5))/6 = 1.75/6 = 7/24
%   gamma_2 = sum(x(3:6).*x(1:4))/6 = 6/6    = 1
%   w_1 = 1 - 1/3 = 2/3, w_2 = 1 - 2/3 = 1/3
%   sigma2 = gamma_0 + 2*w_1*gamma_1 + 2*w_2*gamma_2 = 143/36
%   se = sqrt(sigma2/6), DM = dBar/se, alpha = 0.5*erfc(DM/sqrt(2)),
%   p = erfc(abs(DM)/sqrt(2))
d = [1; 3; 2; 5; 4; 6];
dm = dieboldMariano(d);

lag = floor(4*(6/100)^(2/9));
dBar = 21/6;
sigma2 = 35/12 + 2*(2/3)*(7/24) + 2*(1/3)*1;
se = sqrt(sigma2/6);
DM = dBar/se;
alpha = 0.5*erfc(DM/sqrt(2));
p = erfc(abs(DM)/sqrt(2));

verifyEqual(tc, dm.n, 6);
verifyEqual(tc, dm.lag, lag);
verifyEqual(tc, dm.dBar, dBar, 'AbsTol', 1e-12);
verifyEqual(tc, dm.se, se, 'AbsTol', 1e-12);
verifyEqual(tc, dm.DM, DM, 'AbsTol', 1e-12);
verifyEqual(tc, dm.alpha, alpha, 'AbsTol', 1e-12);
verifyEqual(tc, dm.p, p, 'AbsTol', 1e-12);
end

function testSymmetry(tc)
% Byter man plats på A och B (d -> -d) ska alpha_AB + alpha_BA = 1 och
% p_AB = p_BA, oavsett förlustdifferensens värden.
rng(3);
d = 1e-3*randn(50, 1) + 2e-4;
dmAB = dieboldMariano(d);
dmBA = dieboldMariano(-d);
verifyEqual(tc, dmAB.alpha + dmBA.alpha, 1, 'AbsTol', 1e-12);
verifyEqual(tc, dmAB.p, dmBA.p, 'AbsTol', 1e-12);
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

function testExplicitLag(tc)
% Valfritt antal lags L. Samma d som i testFormulaByHand (n = 6, där
% regeln ger L = 2): med L = 2 ska resultatet bli detsamma som med
% regeln, med L = 1 är sigma2 = gamma_0 + 2*(1/2)*gamma_1, med L = 0
% (ingen autokorrelation) är sigma2 = gamma_0, och L större än n - 1
% begränsas till n - 1.
d = [1; 3; 2; 5; 4; 6];
dmRule = dieboldMariano(d);
dm2 = dieboldMariano(d, 2);
verifyEqual(tc, dm2.lag, 2);
verifyEqual(tc, dm2.se, dmRule.se, 'AbsTol', 1e-15);
verifyEqual(tc, dieboldMariano(d, []).lag, dmRule.lag);

dm1 = dieboldMariano(d, 1);
verifyEqual(tc, dm1.lag, 1);
verifyEqual(tc, dm1.se, sqrt((35/12 + 7/24)/6), 'AbsTol', 1e-12);

dm0 = dieboldMariano(d, 0);
verifyEqual(tc, dm0.lag, 0);
verifyEqual(tc, dm0.se, sqrt((35/12)/6), 'AbsTol', 1e-12);

verifyEqual(tc, dieboldMariano(d, 40).lag, 5);
end
