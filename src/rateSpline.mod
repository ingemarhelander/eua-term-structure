# Steg 1: spline för räntekurvan (rapport ekv 17). Inte implementerad.
# All splinestruktur byggs i MATLAB och skickas in som parametrar:
#   H (krökning), Aeq (kontinuitet), L (integralrader vid t0 och
#   betalningsdagar), delta, K, vikter E.
# var xi{1..4n}; var z{1..nO};
# minimize: sum H*xi*xi + 1/2 sum E*z^2
# subject to kontinuitet: Aeq*xi = 0
#            ois{i}: exp(-L[t0]*xi) - exp(-L[tN]*xi)
#                    - (K[i] - z[i]) * sum delta*exp(-L[tPay]*xi) = 0
