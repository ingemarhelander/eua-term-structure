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
% Startvärde: xi0 (föregående dag). Om xi0 saknas eller antalet knutar
% ändrats används en platt kurva på OIS-räntornas medelvärde.
%
% Indata:
%   ois   day.ois från selectDay (K, T, sched)
%   par   använder lambdaR, oisBands, oisWeights, gR
%   xi0   startvärde, [] = platt kurva
%   ampl  struct från amplInit
% Utdata:
%   curve  struct med fälten sp, xi, solved (true om IPOPT löste problemet)
%   z      nO x 1 fel i noterad ränta (decimalform)

nO = numel(ois.K);
sp = splineMatrices([0; ois.T], par.gR);
nX = 4*sp.n;
if numel(xi0) ~= nX
  xi0 = kron(ones(sp.n, 1), [mean(ois.K); 0; 0; 0]);   % platt kurva
end

% Tidpunkter: för varje OIS först t0, sedan betalningarna
t = []; delta = [];
i0 = zeros(nO, 1); iN = i0;
for i = 1:nO
  s = ois.sched(i);
  i0(i) = numel(t) + 1;
  t = [t; s.t0; s.tPay];                        %#ok<AGROW>
  delta = [delta; 0; s.delta];                  %#ok<AGROW>
  iN(i) = numel(t);
end
w = par.oisWeights(discretize(ois.T, [0, par.oisBands, inf]));
E = par.lambdaR * w(:);

% Skriv dagens data till AMPL
fid = fopen(ampl.dat, 'w');
fprintf(fid, 'param nX := %d;\nparam nO := %d;\nparam nP := %d;\nparam nC := %d;\n', ...
        nX, nO, numel(t), size(sp.Aeq, 1));
writeMatrix(fid, 'H', sp.H);
writeMatrix(fid, 'Aeq', sp.Aeq);
writeMatrix(fid, 'L', splineIntegral(sp, t));
writeVector(fid, 'delta', delta);
writeVector(fid, 'i0', i0);
writeVector(fid, 'i1', i0 + 1);
writeVector(fid, 'iN', iN);
writeVector(fid, 'K', ois.K);
writeVector(fid, 'E', E);
writeVector(fid, 'xi0', xi0);
fclose(fid);

% Kör AMPL och läs resultatet
if isfile(ampl.out), delete(ampl.out); end
[status, msg] = system(sprintf('"%s" "%s"', ampl.exe, ampl.run));
if status ~= 0 || ~isfile(ampl.out)
  error('fitRateCurve:ampl', 'AMPL misslyckades:\n%s', msg);
end
out = strsplit(strtrim(fileread(ampl.out)), newline);
curve.solved = strcmp(strtrim(out{1}), 'solved');
if ~curve.solved
  warning('fitRateCurve:solve', 'IPOPT: %s', out{1});
end
val = str2double(out(2:end))';

curve.sp = sp;
curve.xi = val(1:nX);
z = val(nX+1:end);
end

function writeMatrix(fid, name, M)
% Glesa matriser som (rad, kolumn, värde); övriga element är 0 (default)
[r, c, v] = find(M);
fprintf(fid, 'param %s :=\n', name);
fprintf(fid, '%d %d %.17g\n', [r, c, v]');
fprintf(fid, ';\n');
end

function writeVector(fid, name, v)
fprintf(fid, 'param %s :=\n', name);
fprintf(fid, '%d %.17g\n', [(1:numel(v))', v(:)]');
fprintf(fid, ';\n');
end
