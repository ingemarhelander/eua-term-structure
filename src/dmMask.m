function [ok, solvedAll] = dmMask(errs, curves)
% DMMASK Gemensam mask för jämförelsen av metoder (runDM, robustDM).
%
% En observation (dag t, kontrakt/löptid j) ingår om alla metoder har ett
% fel som inte är NaN, och hela dagar där steg 1 (räntekurvan) inte löstes
% för någon av metoderna tas bort för alla. Då jämförs alla metoder på
% exakt samma underlag.
%
% Indata:
%   errs     1 x M cell, K x n leave-one-out-fel per metod (NaN = saknas)
%   curves   1 x M cell, K x 1 cell med räntekurvor per metod (curveR i
%            results*.mat), där varje element har fältet solved
% Utdata:
%   ok         K x n logisk, true där observationen ingår
%   solvedAll  K x 1 logisk, true där steg 1 löstes för alla metoder

solvedAll = true(numel(curves{1}), 1);
for m = 1:numel(curves)
  solvedAll = solvedAll & reshape(cellfun(@(c) c.solved, curves{m}), [], 1);
end
ok = repmat(solvedAll, 1, size(errs{1}, 2));
for m = 1:numel(errs)
  ok = ok & ~isnan(errs{m});
end
end
