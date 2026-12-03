function e = looFutures(day, Rfut, par)
% LOOFUTURES Leave-one-out-prissättningsfel för futures (rapport ekv 20, 22).
%
% För j = 2..nq-1: ta bort kontrakt j (och dess knut), skatta fitConvYield
% på resten och prissätt kontrakt j. Första och sista kontraktet utesluts
% inte (NaN).
%   e_j = ln F_j - ln F*_{-j}(T_j),  F* = S*exp(zS + R(T_j) - Q(T_j))  (ekv 21)
% Q(T_j) = splineIntegral(curve.sp, T_j) * curve.xi
%
% Indata:
%   day     från selectDay
%   Rfut    nq x 1, R(T_j)
%   par     inställningar
% Utdata:
%   e       nq x 1 fel i ln F (NaN för första och sista)

error('Not implemented');
end
