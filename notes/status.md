# Status – 4 december 2026

Grundimplementationen av metoden i rapportens kapitel 4 är klar och körs på
riktig data. Kvar är referensmetoderna och utvärderingen.

## Klart

| Del (rapporten) | Status |
|---|---|
| 4.1 Data och konventioner | Klart. OIS-schema med TARGET2-helgdagar |
| 4.2 Spline | Klart. Vikt på krökningen i början av kurvan finns som inställning (`gR`, `gQ`) men används inte än |
| 4.3 Steg 1, räntekurva | Klart. IPOPT löser alla dagar; samma kurva från platt start och från föregående dag (testat på riktiga dagar) |
| 4.4 Steg 2, convenience yield | Klart, med spotfel `z_S` |
| 4.5 Val av λ | Klart (`scripts/tuneLambda.m`) |
| 4.6 Referensmetoder | Ej påbörjat |
| 4.6 Diebold–Mariano | Ej påbörjat |

18 enhetstester, alla går igenom (`runtests('tests')`).

## Data
- **Period:** 2021-05-03 – 2026-12-02, 1438 handelsdagar. Spotserien (ICE EUA
  Daily Future, `ECEFDc1`) börjar 2021-05-03 och styr perioden.
  Träning t.o.m. 2024-12-31, test därefter.
- **Futures:** ICE EUA (CFI2), alla månader, avräkningspris. 13–19 kontrakt
  per dag efter att kontrakt med mindre än en månad kvar tagits bort.
  EEX används inte (samma priser, inga nya löptider).
- **Förfallodagar:** fliken `QA_Contracts`; saknas datum för ett utgånget
  kontrakt används sista dagen med pris. Novemberkontraktet 2026 saknar
  förfallodag och utesluts (påverkar bara de två sista dagarna).
- **OIS:** €STR, 17 löptider: 1W, 1M, 2M, 3M, 6M, 9M, 1Y, 18M, 2Y–10Y, fält
  MID. 11–17 per dag. Täcker alltid futures (längsta ca 6,6 år).

## Straffvikter (valda med leave-one-out, var 10:e träningsdag)

| Vikt | Valt | Leave-one-out-RMSE | Kommentar |
|---|---|---|---|
| λ₁ (OIS) | 1e5 | 1,41 bp | Tydligt minimum; 1e7–1e9 ger 5–10 bp |
| λ₂ (futures) | 1e3 | 9,8 bp (yield) | Platt mellan 1e2 och 1e3 |
| λ_S (spot) | 1e4 | – | Påverkar felet knappt (9,78–9,83 bp) |

## Resultat (runModel med valda λ)
- **OIS-fel i skattningen:** små; IPOPT löser alla 1438 dagar.
- **Leave-one-out-fel futures, RMSE i ln F:** träning 14,7 bp, test 8,4 bp.
  Växer med löptiden (2–5 bp under 1 år, 15–20 bp för 3–5 år), vilket är
  väntat eftersom ett yield-fel multipliceras med T.
- **December mot övriga månader:** ingen tydlig skillnad inom samma
  löptidsband. Undantag: övriga månader 3–5 år på testperioden (45 bp, få
  observationer, kvartalskontrakt 2028–2029) – värt att titta på.
- **Spotfel `z_S`:** ±0,3 %, störst 2022–2023.
- **Convenience yield:** negativ nästan hela perioden, nu ca −1 %. Hösten 2022
  ned mot −6 %: kontrollerat mot råpriserna (futures 6,6 %/år över spot,
  räntan 2,5 %), alltså marknaden, i linje med Bredin & Parsons.
- **Futuresfelen påverkas inte av räntekurvan:** samma fel med R = 0. Ett fel
  i R tas upp av Q, så räntekurvan måste utvärderas mot OIS (rapport 4.6).

Figurer: kör `plotting/plotResults.m` (PNG i `results/`).

## Avvikelser från rapporten (v1.0) att föra in
- Alla futureskontrakt, inte bara december (Jörgen).
- Spotfel `z_S` i steg 2, med egen vikt λ_S (Jörgen).
- Steg 2 löses som KKT-system i MATLAB, inte i AMPL.
- λ₁ väljs med leave-one-out, inte 1 bp-regeln (Jörgen).
- Exakta OIS-löptider (listan ovan) och startvärde första dagen (platt kurva
  på OIS-räntornas medel).
- Felen för λ₂ mäts i yield-enheter (ekv 21), utvärderingen i ln F (ekv 23).

## Kvar
1. **Referensmetoder** (rapport 4.6), i samma två steg och med λ valda på samma
   sätt: bootstrap med interpolering (Hagan & West – välj metod och storhet)
   och den diskretiserade metoden (Blomvall 2017, `forwardRatesLS.mod` från lab 5).
2. **Utvärdering:** tabeller per metod och löptid, OIS leave-one-out för
   räntekurvan, Diebold–Mariano med Newey–West (ekv 24–25).
3. **Valfritt:** prova lägre krökningsvikt de första två åren (Jörgen 4.2).
   Undersök: (a) de stora felen för kvartalskontrakt 3–5 år, (b) toppar i
   `z_S` och skiften i `f_q` runt decemberförfallen, (c) perioder där
   leave-one-out-felet ligger på en jämn högre nivå (troligen ett kontrakt
   med avvikande pris). OIS-felens sågtandsmönster följer troligen ECB:s
   möten (€STR ändras i steg) – bra att diskutera i rapporten.
4. **Rapporten:** Jörgens kommentarer (syfte, avgränsningar, referensmetoder,
   stycket i referenslistan) och avvikelserna ovan.
