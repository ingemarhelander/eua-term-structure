function tests = testDmImprovement
% Tester för dmImprovement (Söderbäck, Blomvall & Singull 2022, Entropy
% 24(1) 95): sqrt(2/pi)*sqrt(d̄) som genomsnittlig förbättring i felenheten.
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
end

function testMatchesMeanAbsoluteError(tc)
% A = 0 (perfekt) och B ~ N(0, δ²): d̄ = mean(A² - B²) ≈ -δ², och
% förbättringen ska vara ≈ -E|B| = -sqrt(2/pi)*δ, skattat med -mean(|B|)
rng(4);
n = 1e5; delta = 0.2;
A = zeros(n, 1);
B = delta * randn(n, 1);
imp = dmImprovement(mean(A.^2 - B.^2));
verifyEqual(tc, imp, -mean(abs(B)), 'RelTol', 0.01);
end

function testSign(tc)
% Negativt d̄ (A bättre) ger negativ förbättring, positivt d̄ positiv,
% och byte av A och B ger samma storlek med omvänt tecken
verifyEqual(tc, dmImprovement(-4), -2*sqrt(2/pi), 'AbsTol', 1e-15);
verifyEqual(tc, dmImprovement(4), 2*sqrt(2/pi), 'AbsTol', 1e-15);
verifyEqual(tc, dmImprovement([-0.09; 0.09]), [-0.3; 0.3]*sqrt(2/pi), 'AbsTol', 1e-15);
end

function testZero(tc)
% Identiska metoder: ingen förbättring (inte NaN), och NaN följer med
verifyEqual(tc, dmImprovement(0), 0);
verifyEqual(tc, dmImprovement([0 NaN]), [0 NaN]);
end
