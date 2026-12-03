function [curve, z] = fitRateCurve(ois, par, xi0, ampl)
% FITRATECURVE Steg 1: terminsräntekurvan f_r ur OIS (rapport 4.3, ekv 17).
%
%   min  xi'*H*xi + 1/2 z'*E*z
%   då   Aeq*xi = 0                                           (ekv 12)
%        D(t0) - D(tN) - (K - z) * sum(delta .* D(tPay)) = 0  (ekv 16)
%   där D(t) = exp(-L(t)*xi), E = lambdaR * diag(w(T)) och
%   w = trappstegsvikter per löptidsband (par.oisBands, par.oisWeights).
%
% Knutar i 0 och i OIS-kontraktens förfall. Olinjärt -> AMPL + IPOPT
% (rateSpline.mod). MATLAB bygger H, Aeq och L, AMPL löser bara problemet.
% Kör 'reset data' i AMPL innan nya parametrar sätts för dagen.
% Om antalet knutar ändrats (en OIS saknas) passar inte xi0, använd då nollor.
%
% Indata:
%   ois   day.ois från selectDay
%   par   använder lambdaR, oisBands, oisWeights, gR
%   xi0   startvärde (föregående dag), [] = nollor
%   ampl  AMPL-objekt från amplInit (startas en gång i main.m)
% Utdata:
%   curve  struct med fälten sp, xi
%   z      nO x 1 fel i noterad ränta (decimalform)

error('Not implemented');
end
