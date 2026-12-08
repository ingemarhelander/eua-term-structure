# Steg 1, referensmetod: diskretiserad räntekurva (Blomvall 2017, lab 5:s
# forwardRatesLS.mod) med samma OIS-villkor som splinen (rapport ekv 16).
# En terminsränta per dag, f[s] gäller på [s*dt, (s+1)*dt).
#   min  sum g*((f[t+1] - 2f[t] + f[t-1]) / dt^2)^2 * dt + 1/2 sum E*z^2
#   då   D(t0) - D(tN) - (K - z) * sum delta*D(tPay) = 0         (ekv 16)
#   där  D(t) = exp(-I[t/dt]),  I[s] = dt * sum_{u < s} f[u]
# I är en egen variabel (linjära villkor) så att Hessianen blir gles.

param n;                               # antal dagar (terminsräntor)
param dt;                              # dagsteg [år]
param nO;                              # antal OIS
param nP;                              # antal tidpunkter (t0 och betalningar)

param M{1..nP} integer >= 0, <= n;     # tidpunkten i dagar
param delta{1..nP} default 0;          # periodlängd ACT/360 för betalningar
param i0{1..nO};                       # index för starttiden t0
param i1{1..nO};                       # index för första betalningen
param iN{1..nO};                       # index för sista betalningen
param K{1..nO};                        # noterad OIS-ränta (decimalform)
param E{1..nO};                        # straffvikt på felet
param g{1..n-2} default 1;             # vikt på krökningen (par.gR)
param f0{0..n-1};                      # startvärde
param I0{0..n};                        # startvärde, I0[s] = dt * sum_{u < s} f0[u]

var f{0..n-1};
var I{0..n};
var z{1..nO};

minimize obj:
  sum{t in 1..n-2} g[t] * ((f[t+1] - 2*f[t] + f[t-1]) / dt^2)^2 * dt
  + 0.5 * sum{i in 1..nO} E[i] * z[i]^2;

subject to start: I[0] = 0;

subject to cum{s in 0..n-1}: I[s+1] = I[s] + dt * f[s];

subject to ois{i in 1..nO}:
  exp(-I[M[i0[i]]]) - exp(-I[M[iN[i]]])
  - (K[i] - z[i]) * sum{p in i1[i]..iN[i]} delta[p] * exp(-I[M[p]]) = 0;
