function [curve, z] = fitRateCurveDisc(ois, par, f0, ampl)
% FITRATECURVEDISC Referensmetod, steg 1: diskretiserad räntekurva ur OIS (rapport 4.6).
%
% Blomvalls (2017) diskretiserade metod, som lab 5:s forwardRatesLS.mod,
% men med samma OIS-villkor och felstraff som splinen (fitRateCurve):
%   min  sum_t g(t*dt) * ((f_{t+1} - 2f_t + f_{t-1}) / dt^2)^2 * dt + 1/2 z'*E*z
%   då   D(t0) - D(tN) - (K - z) * sum(delta .* D(tPay)) = 0   (ekv 16)
% där f_s är terminsräntan dag s (dt = 1/365), D(t) = exp(-dt * sum_{s < t/dt} f_s),
% E = lambdaRDisc * diag(w(T)) med samma trappstegsvikter w som splinen och
% g = par.gR (vikt på krökningen, [] = ettor, samma som splinen).
% Summan approximerar int f''^2, så lambdaRDisc har samma betydelse som lambdaR.
% Kurvan har en terminsränta per dag fram till sista OIS-betalningen.
% Olinjärt -> AMPL + IPOPT (rateDisc.mod).
%
% Indata:
%   ois   day.ois från selectDay (K, T, sched)
%   par   använder lambdaRDisc, oisBands, oisWeights, gR
%   f0    startvärde (t.ex. föregående dags f). Annan längd: förlängs platt
%         eller kortas. [] = platt kurva på OIS-räntornas medelvärde.
%   ampl  struct från discAmplInit
% Utdata:
%   curve  struct med fälten f (n x 1), dt och solved, se discIntegral
%   z      nO x 1 fel i noterad ränta (decimalform)

dt = 1/365;
nO = numel(ois.K);

% Tidpunkter i dagar: för varje OIS först t0, sedan betalningarna
t = []; delta = [];
i0 = zeros(nO, 1); iN = i0;
for i = 1:nO
  s = ois.sched(i);
  i0(i) = numel(t) + 1;
  t = [t; s.t0; s.tPay];                        %#ok<AGROW>
  delta = [delta; 0; s.delta];                  %#ok<AGROW>
  iN(i) = numel(t);
end
M = round(t / dt);                              % ACT/365, alltså hela dagar
n = max(M);

% Startvärde
if isempty(f0)
  f0 = mean(ois.K) * ones(n, 1);
elseif numel(f0) >= n
  f0 = f0(1:n);
else
  f0 = [f0(:); f0(end) * ones(n - numel(f0), 1)];
end
I0 = [0; dt * cumsum(f0)];

w = par.oisWeights(discretize(ois.T, [0, par.oisBands, inf]));
E = par.lambdaRDisc * w(:);

% Skriv dagens data till AMPL
fid = fopen(ampl.dat, 'w');
fprintf(fid, 'param n := %d;\nparam dt := %.17g;\nparam nO := %d;\nparam nP := %d;\n', ...
        n, dt, nO, numel(t));
writeVector(fid, 'M', M, 1);
writeVector(fid, 'delta', delta, 1);
writeVector(fid, 'i0', i0, 1);
writeVector(fid, 'i1', i0 + 1, 1);
writeVector(fid, 'iN', iN, 1);
writeVector(fid, 'K', ois.K, 1);
writeVector(fid, 'E', E, 1);
if ~isempty(par.gR)
  writeVector(fid, 'g', par.gR((1:n-2)' * dt), 1);   % krökningen i dag t
end
writeVector(fid, 'f0', f0, 0);
writeVector(fid, 'I0', I0, 0);
fclose(fid);

% Kör AMPL och läs resultatet. Upp till tre försök: licensen förnyas över
% internet och kan misslyckas tillfälligt ("Short term lease expired").
for attempt = 1:3
  if isfile(ampl.out), delete(ampl.out); end
  [status, msg] = system(sprintf('"%s" "%s"', ampl.exe, ampl.run));
  if status == 0 && isfile(ampl.out), break; end
  if attempt < 3, pause(10); end
end
if status ~= 0 || ~isfile(ampl.out)
  error('fitRateCurveDisc:ampl', 'AMPL misslyckades:\n%s', msg);
end
out = strsplit(strtrim(fileread(ampl.out)), newline);
curve.solved = strcmp(strtrim(out{1}), 'solved');
if ~curve.solved
  warning('fitRateCurveDisc:solve', 'IPOPT: %s', out{1});
end
val = str2double(out(2:end))';

curve.f = val(1:n);
curve.dt = dt;
z = val(n+1:end);
end

function writeVector(fid, name, v, first)
% Index från first (AMPL-mängden börjar på 0 för f0 och I0, annars 1)
fprintf(fid, 'param %s :=\n', name);
fprintf(fid, '%d %.17g\n', [(first:first+numel(v)-1)', v(:)]');
fprintf(fid, ';\n');
end
