# Steg 1: kubisk spline för räntekurvan f_r ur OIS (rapport ekv 17).
# All splinestruktur byggs i MATLAB (fitRateCurve.m) och skickas in som data.
#   min  xi'*H*xi + 1/2 sum E*z^2
#   då   Aeq*xi = 0                                               (ekv 12)
#        D(t0) - D(tN) - (K - z) * sum delta*D(tPay) = 0         (ekv 16)

param nX;                              # antal koefficienter (4n)
param nO;                              # antal OIS
param nP;                              # antal tidpunkter (t0 och betalningar)
param nC;                              # antal kontinuitetsvillkor

param H{1..nX, 1..nX} default 0;       # krökningsmatris (ekv 13)
param Aeq{1..nC, 1..nX} default 0;     # kontinuitet i f, f', f'' (ekv 12)
param L{1..nP, 1..nX} default 0;       # int_0^t f = L*xi i varje tidpunkt (ekv 14)
param delta{1..nP} default 0;          # periodlängd ACT/360 för betalningar
param i0{1..nO};                       # index för starttiden t0
param i1{1..nO};                       # index för första betalningen
param iN{1..nO};                       # index för sista betalningen
param K{1..nO};                        # noterad OIS-ränta (decimalform)
param E{1..nO};                        # straffvikt på felet
param xi0{1..nX};                      # startvärde

var xi{1..nX};
var z{1..nO};
var D{p in 1..nP} = exp(-sum{k in 1..nX} L[p,k] * xi[k]);   # diskonteringsfaktor

minimize obj:
  sum{j in 1..nX, k in 1..nX} H[j,k] * xi[j] * xi[k] + 0.5 * sum{i in 1..nO} E[i] * z[i]^2;

subject to cont{c in 1..nC}:
  sum{k in 1..nX} Aeq[c,k] * xi[k] = 0;

subject to ois{i in 1..nO}:
  D[i0[i]] - D[iN[i]] - (K[i] - z[i]) * sum{p in i1[i]..iN[i]} delta[p] * D[p] = 0;
