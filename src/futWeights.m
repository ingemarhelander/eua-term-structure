function w = futWeights(fut, par)
% FUTWEIGHTS Vikter w_j på futuresfelen z_j i steg 2 (fitConvYield).
%
% w = par.futWeights(fut), normerad till geometriskt medel 1 över dagens
% kontrakt, så att lambdaQ har samma skala oavsett profil (som i
% tuneWeightsFut). Saknas par.futWeights, eller är den tom, blir alla vikter 1.
%
% Indata:
%   fut   day.fut från selectDay (F, T, isDec)
%   par   använder futWeights
% Utdata:
%   w     nq x 1 vikter

nq = numel(fut.T);
if ~isfield(par, 'futWeights') || isempty(par.futWeights)
  w = ones(nq, 1);
  return
end
w = reshape(par.futWeights(fut), [], 1);
assert(numel(w) == nq && all(w > 0), 'futWeights:size', 'par.futWeights måste ge %d positiva vikter.', nq);
w = w / exp(mean(log(w)));
end
