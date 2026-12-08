function curve = bootConvYield(fut, S, Rfut)
% BOOTCONVYIELD Referensmetod, steg 2: convenience yield f_q ur futures med bootstrap (rapport 4.6).
%
% Givet R(T_j) från steg 1 ger varje kontrakt Q(T_j) direkt ur ekv 6:
%   Q(T_j) = R(T_j) - ln(F_j / S)
% Q interpoleras linjärt mellan knutarna (samma "raw interpolation" som i
% bootRateCurve), dvs. f_q är styckvis konstant. Knutar i 0 (Q = 0) och i
% futures förfall. Kurvan går exakt genom alla priser och har inga
% parametrar. Inget spotfel skattas (zS = 0).
%
% Indata:
%   fut   struct med F (nq x 1) och T (nq x 1, stigande)
%   S     spotpris
%   Rfut  nq x 1, R(T_j) från steg 1
% Utdata:
%   curve  struct med fälten knots ((nq+1) x 1) och f (nq x 1), se bootIntegral

knots = [0; fut.T(:)];
Q = [0; Rfut(:) - log(fut.F(:) / S)];
curve.knots = knots;
curve.f = diff(Q) ./ diff(knots);              % lutningen i Q = convenience yield
end
