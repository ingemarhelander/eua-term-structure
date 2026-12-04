function ampl = amplInit(amplPath)
% AMPLINIT Förbereder körning av AMPL med IPOPT för steg 1.
%
% AMPL anropas som program (system), inte via MATLAB-API:t, eftersom
% API:t kräver Java som inte följer med nyare MATLAB. fitRateCurve skriver
% dagens data till ampl.dat, kör ampl.run och läser svaret från ampl.out.
% Kontrollerna av sökvägar kommer från forwardRates.m (lab 5).
%
% Indata:
%   amplPath  mapp med ampl(.exe) och ipopt(.exe), t.ex. getenv('AMPL_PATH')
% Utdata:
%   ampl      struct med sökvägar (exe, dat, run, out)

if isempty(amplPath) || ~isfolder(amplPath)
  error('amplInit:path', ['Hittar inte AMPL-mappen "%s". Sätt t.ex. ' ...
        'setenv(''AMPL_PATH'', ''C:\\...\\AMPL'') i startup.m.'], amplPath);
end
ampl.exe = fullfile(amplPath, 'ampl.exe');
if ~isfile(ampl.exe), ampl.exe = fullfile(amplPath, 'ampl'); end
solver = fullfile(amplPath, 'ipopt');
if ~isfile(ampl.exe) || ~(isfile(solver) || isfile([solver '.exe']))
  error('amplInit:path', 'ampl och ipopt måste ligga i "%s".', amplPath);
end

% Arbetsfiler i en tillfällig mapp, en per MATLAB-process (så att flera
% körningar samtidigt inte skriver över varandras filer)
workDir = fullfile(tempdir, sprintf('eua_ampl_%d', feature('getpid')));
if ~isfolder(workDir), mkdir(workDir); end
ampl.dat = fullfile(workDir, 'day.dat');
ampl.run = fullfile(workDir, 'day.run');
ampl.out = fullfile(workDir, 'day.out');
mod = fullfile(fileparts(mfilename('fullpath')), 'rateSpline.mod');

% Körskript: läs modell och data, sätt startvärde, lös, skriv resultat
q = @(p) ['"' strrep(p, '\', '/') '"'];        % AMPL vill ha / i sökvägar
fid = fopen(ampl.run, 'w');
fprintf(fid, 'model %s;\ndata %s;\n', q(mod), q(ampl.dat));
fprintf(fid, 'let {k in 1..nX} xi[k] := xi0[k];\n');
fprintf(fid, 'option solver %s;\n', q(solver));
fprintf(fid, 'option ipopt_options "print_level=0";\n');
fprintf(fid, 'solve;\n');
fprintf(fid, 'printf "%%s\\n", solve_result >> %s;\n', q(ampl.out));
fprintf(fid, 'printf {k in 1..nX}: "%%.17g\\n", xi[k] >> %s;\n', q(ampl.out));
fprintf(fid, 'printf {i in 1..nO}: "%%.17g\\n", z[i] >> %s;\n', q(ampl.out));
fprintf(fid, 'close %s;\n', q(ampl.out));
fclose(fid);
end
