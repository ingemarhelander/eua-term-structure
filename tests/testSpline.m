function tests = testSpline
% Tester för splineMatrices, splineIntegral och splineEval.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
rng(1);
tc.TestData.sp = splineMatrices([0; 0.3; 1; 2.5; 4]);
Z = null(tc.TestData.sp.Aeq);
tc.TestData.xi = Z * randn(size(Z, 2), 1);   % uppfyller splinevillkoren
end

function testIntegral(tc)
% L*xi ska vara lika med numerisk integral av f, även efter sista knuten
sp = tc.TestData.sp; xi = tc.TestData.xi;
T = [0; 0.1; 0.3; 1.7; 4; 5];
num = arrayfun(@(t) integral(@(s) splineEval(sp, xi, s')', 0, t), T);
verifyEqual(tc, splineIntegral(sp, T) * xi, num, 'AbsTol', 1e-10, 'RelTol', 1e-7);
end

function testCurvature(tc)
% xi'*H*xi ska vara lika med int f''^2 (f'' med finita differenser)
sp = tc.TestData.sp; xi = tc.TestData.xi;
h = 1e-4;
f2 = @(s) (splineEval(sp, xi, s+h) - 2*splineEval(sp, xi, s) + splineEval(sp, xi, s-h)) / h^2;
num = 0;
for k = 1:sp.n                                % integrera per intervall (f'' är linjär där)
  num = num + integral(@(s) f2(s')'.^2, sp.knots(k) + 2*h, sp.knots(k+1) - 2*h);
end
verifyEqual(tc, xi' * sp.H * xi, num, 'RelTol', 1e-3);
end

function testContinuity(tc)
% f, f' och f'' ska vara kontinuerliga i de inre knutarna
sp = tc.TestData.sp; xi = tc.TestData.xi;
h = 1e-7;
k = sp.knots(2:end-1);
verifyEqual(tc, splineEval(sp, xi, k - h), splineEval(sp, xi, k + h), 'AbsTol', 1e-5);
end

function testTerminalDerivative(tc)
sp = tc.TestData.sp; xi = tc.TestData.xi;
i = 4*sp.n - 3;
D = sp.Delta(end);
fPrimeEnd = xi(i+1) + 2*D*xi(i+2) + 3*D^2*xi(i+3);
verifyEqual(tc, fPrimeEnd, 0, 'AbsTol', 1e-10);
end

function testWeight(tc)
% Konstant vikt 2 ska ge dubbla krökningsmatrisen
sp = tc.TestData.sp;
sp2 = splineMatrices(sp.knots, @(tau) 2*ones(size(tau)));
verifyEqual(tc, sp2.H, 2*sp.H, 'AbsTol', 1e-12);
end

function testWeightVaries(tc)
% LSExp-vikten varierar inom intervallen: xi'*H*xi = int g f''^2
xi = tc.TestData.xi;
g = @(tau) 4.^min(tau - 2, 0);
sp = splineMatrices(tc.TestData.sp.knots, g);
h = 1e-4;
f2 = @(s) (splineEval(sp, xi, s+h) - 2*splineEval(sp, xi, s) + splineEval(sp, xi, s-h)) / h^2;
num = 0;
for k = 1:sp.n
  num = num + integral(@(s) g(s) .* f2(s')'.^2, sp.knots(k) + 2*h, sp.knots(k+1) - 2*h);
end
verifyEqual(tc, xi' * sp.H * xi, num, 'RelTol', 1e-3);
end
