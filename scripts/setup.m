%% setup.m - Engångsinställning av AMPL på den här datorn
% Kör en gång per dator. Välj mappen som innehåller ampl(.exe) och
% ipopt(.exe), t.ex. AMPL-mappen från lab 5. Sökvägen sparas i
% config/local.txt (gitignorerad) och läses sedan av config.m.

root = fileparts(fileparts(mfilename('fullpath')));   % repots rot
amplPath = uigetdir(pwd, 'Välj AMPL-mappen (med ampl och ipopt)');
if isequal(amplPath, 0)
  error('setup:cancel', 'Ingen mapp vald.');
end

hasFile = @(name) isfile(fullfile(amplPath, name)) || isfile(fullfile(amplPath, [name '.exe']));
if ~hasFile('ampl') || ~hasFile('ipopt')
  error('setup:ampl', 'Hittar inte både ampl och ipopt i "%s".', amplPath);
end

fid = fopen(fullfile(root, 'config', 'local.txt'), 'w');
fprintf(fid, '%s\n', amplPath);
fclose(fid);
fprintf('AMPL hittad i %s\nSparat i config/local.txt. Nu kan scripts/runModel.m köras.\n', amplPath);
