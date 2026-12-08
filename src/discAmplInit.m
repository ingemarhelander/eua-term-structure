function ampl = discAmplInit(amplPath)
% DISCAMPLINIT Förbereder AMPL med IPOPT för den diskretiserade räntekurvan.
%
% Som amplInit (samma kontroller och arbetsmapp), men med egna filer
% (disc.dat, disc.run, disc.out) och modellen rateDisc.mod, så att splinen
% och den diskretiserade metoden kan köras i samma MATLAB-process.
%
% Indata:
%   amplPath  mapp med ampl(.exe) och ipopt(.exe), par.amplPath från config
% Utdata:
%   ampl      struct med sökvägar (exe, dat, run, out)

ampl = amplInit(amplPath);                     % kontrollerar sökvägarna
workDir = fileparts(ampl.dat);
ampl.dat = fullfile(workDir, 'disc.dat');
ampl.run = fullfile(workDir, 'disc.run');
ampl.out = fullfile(workDir, 'disc.out');
mod = fullfile(fileparts(mfilename('fullpath')), 'rateDisc.mod');
solver = fullfile(amplPath, 'ipopt');

% Körskript: läs modell och data, sätt startvärde, lös, skriv resultat
q = @(p) ['"' strrep(p, '\', '/') '"'];        % AMPL vill ha / i sökvägar
fid = fopen(ampl.run, 'w');
fprintf(fid, 'model %s;\ndata %s;\n', q(mod), q(ampl.dat));
fprintf(fid, 'let {s in 0..n-1} f[s] := f0[s];\n');
fprintf(fid, 'let {s in 0..n} I[s] := I0[s];\n');
fprintf(fid, 'option solver %s;\n', q(solver));
fprintf(fid, 'option ipopt_options "print_level=0 max_iter=500";\n');
fprintf(fid, 'solve;\n');
fprintf(fid, 'printf "%%s\\n", solve_result >> %s;\n', q(ampl.out));
fprintf(fid, 'printf {s in 0..n-1}: "%%.17g\\n", f[s] >> %s;\n', q(ampl.out));
fprintf(fid, 'printf {i in 1..nO}: "%%.17g\\n", z[i] >> %s;\n', q(ampl.out));
fprintf(fid, 'close %s;\n', q(ampl.out));
fclose(fid);
end
