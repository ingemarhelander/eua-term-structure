function tests = testOisSchedule
% Tester för oisSchedule (start, betalningar, modified following, ACT/360).
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'src'));
end

function testStartOverWeekend(tc)
% Fredag 4 dec 2026 -> start tisdag 8 dec (två bankdagar)
s = oisSchedule(datetime(2026, 12, 4), '6M');
verifyEqual(tc, s.t0, 4/365, 'AbsTol', 1e-12);
verifyEqual(tc, numel(s.tPay), 1);
% 8 juni 2027 är en tisdag
verifyEqual(tc, s.tPay, days(datetime(2027, 6, 8) - datetime(2026, 12, 4))/365, 'AbsTol', 1e-12);
verifyEqual(tc, s.delta, days(datetime(2027, 6, 8) - datetime(2026, 12, 8))/360, 'AbsTol', 1e-12);
end

function testAnnualPayments(tc)
s = oisSchedule(datetime(2026, 12, 4), 'EUREST18M=');   % kort första period
verifyEqual(tc, numel(s.tPay), 2);
verifyEqual(tc, s.tPay(1), oisSchedule(datetime(2026, 12, 4), '6M').tPay, 'AbsTol', 1e-12);
s = oisSchedule(datetime(2026, 12, 4), '5Y');
verifyEqual(tc, numel(s.tPay), 5);
verifyEqual(tc, sum(s.delta), days(datetime(2031, 12, 8) - datetime(2026, 12, 8))/360, 'AbsTol', 1e-12);
end

function testModifiedFollowing(tc)
% Start torsdag 30 apr 2026, 1M -> lördag 30 maj; följande vardag är i juni,
% så betalningen flyttas bakåt till fredag 29 maj
s = oisSchedule(datetime(2026, 4, 28), '1M');
verifyEqual(tc, s.tPay, days(datetime(2026, 5, 29) - datetime(2026, 4, 28))/365, 'AbsTol', 1e-12);
end

function testTarget2(tc)
% Onsdag 23 dec 2026: 24 dec är bankdag, 25-27 dec inte -> start måndag 28 dec
s = oisSchedule(datetime(2026, 12, 23), '1M');
verifyEqual(tc, s.t0, 5/365, 'AbsTol', 1e-12);
% Onsdag 1 apr 2026: långfredag 3 apr och annandag påsk 6 apr -> start tisdag 7 apr
s = oisSchedule(datetime(2026, 4, 1), '1M');
verifyEqual(tc, s.t0, 6/365, 'AbsTol', 1e-12);
end

function testWeeks(tc)
s = oisSchedule(datetime(2026, 12, 4), '1W');
verifyEqual(tc, s.delta, 7/360, 'AbsTol', 1e-12);
end
