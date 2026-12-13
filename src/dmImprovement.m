function imp = dmImprovement(dBar)
% DMIMPROVEMENT Genomsnittlig förbättring mellan två skattningar, i samma
% enhet som felen (Söderbäck, Blomvall & Singull 2022, Entropy 24(1) 95).
%
% Diebold-Mariano visar bara om skillnaden är signifikant. Om b ~ N(0, s²)
% är E|b| = sqrt(2/pi)*s, så med d̄ = medelvärdet av e_A² - e_B² (t.ex. från
% dieboldMariano på dmLossDiff) är sqrt(2/pi)*sqrt(|d̄|) storleken på den
% genomsnittliga förbättringen. Tecknet följer d̄: negativt värde betyder
% att metod A (splinen) är bättre, positivt att metod B är bättre.
%
% Indata:
%   dBar   medelvärde av förlustdifferensen (felenhet i kvadrat), valfri
%          storlek, NaN tillåtet
% Utdata:
%   imp    förbättring i felenheten (t.ex. €/t om felen är i €/t),
%          samma storlek som dBar

imp = sign(dBar) .* sqrt(2/pi) .* sqrt(abs(dBar));
end
