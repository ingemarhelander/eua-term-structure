function curve = bootRateCurve(ois)
% BOOTRATECURVE Referensmetod, steg 1: räntekurvan f_r ur OIS med bootstrap (rapport 4.6).
%
% "Raw interpolation" (Hagan & West 2006): R(t) = int_0^t f_r interpoleras
% linjärt mellan knutarna, dvs. -ln D(t) är linjär och f_r styckvis konstant.
% Knutar i 0 (R = 0) och i OIS-kontraktens förfall, samma som för splinen.
% OIS tas i stigande löptid. För varje OIS väljs R(T_i) så att swappen är
% värd noll vid den noterade räntan (ekv 16 med z = 0):
%   D(t0) - D(tN) - K * sum(delta .* D(tPay)) = 0,   D(t) = exp(-R(t))
% Betalningar efter föregående knut beror på R(T_i) genom interpoleringen,
% så varje OIS ger en ekvation i en variabel, som löses med fzero.
% Kurvan går exakt genom alla OIS och har inga parametrar.
%
% Indata:
%   ois   day.ois från selectDay (K, T, sched), T stigande
% Utdata:
%   curve  struct med fälten knots ((n+1) x 1), f (n x 1, f_r på varje
%          intervall, se bootIntegral) och solved (true om fzero löste alla)

t = 0;                                         % kända knutar
R = 0;                                         % R i knutarna
curve.solved = true;
for i = 1:numel(ois.K)
  s = ois.sched(i);
  tt = [s.t0; s.tPay];                         % alla <= T_i
  value = @(x) swapValue(interp1([t; ois.T(i)], [R; x], tt), s.delta, ois.K(i));
  [x, ~, flag] = fzero(value, ois.K(i) * ois.T(i));   % start: platt kurva
  if flag ~= 1
    curve.solved = false;
    warning('bootRateCurve:fzero', 'fzero löste inte OIS %d (flagga %d).', i, flag);
  end
  t = [t; ois.T(i)];                           %#ok<AGROW>
  R = [R; x];                                  %#ok<AGROW>
end

curve.knots = t;
curve.f = diff(R) ./ diff(t);                  % lutningen i R = terminsräntan
end

function v = swapValue(R, delta, K)
% Swappens värde per nominellt belopp (ekv 16 med z = 0), R = [R(t0); R(tPay)]
D = exp(-R);
v = D(1) - D(end) - K * sum(delta .* D(2:end));
end
