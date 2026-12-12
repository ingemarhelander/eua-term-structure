# EUA term structure (parametric)

Group 7, Financial Optimization (TPPE61), Linköping University, autumn 2026.

Estimates the term structures of the interest rate and the convenience yield
from EUA futures on ICE, using cubic splines that minimize `∫ f''(τ)² dτ`,
and evaluates how well they price the futures.

**Method (two steps per trading day, see report ch. 4):**
1. Rate curve `f_r` from €STR OIS (nonlinear, AMPL + IPOPT) → `R(T)`
2. Convenience yield `f_q` from all EUA futures, given `R(T)`, with a
   proportional spot error `z_S` (convex QP, solved as a KKT system)

`ln F(T) = ln S + z_S + R(T) − Q(T)`

## Status
Base implementation done: both steps, leave-one-out and choice of λ run on
real data (May 2021 – Dec 2026, 1438 days). Reference methods: bootstrap
done, discretized method (Blomvall) done with its own choice of λ.
Evaluation done: Diebold–Mariano tests per maturity band, the improvement in
euro (Söderbäck, Blomvall & Singull 2022), figures (`plotDM`) and robustness
checks (`robustDM`: Newey–West lags, bid–ask spread, influential days,
half-years).
Open tasks are tracked as GitHub issues.

## Getting started
1. Clone the repo and download `data/` (and `docs/`) from the group's Google
   Drive. Data is never put in Git.
2. Run `scripts/setup.m` once per computer and choose your AMPL folder (with
   `ampl` and `ipopt`, e.g. the one from lab 5). It is saved in
   `config/local.txt` (not in Git). No Java needed.
3. Run `scripts/runModel.m` (about 6 min), then `plotting/plotResults.m`.
   Scripts can be run from any folder.
4. Tests: `runtests('tests')` (AMPL tests are skipped if AMPL is not set up).
5. Results for the report: run `runModel`, `runBootstrap`, `runDisc` and
   `runLooOis` (OIS leave-one-out, in parallel), then `scripts/runReport.m`.
   It writes every table to `results/rapport/resultat.md` (and `csv/`) and
   saves the console output of the evaluation scripts in
   `results/rapport/logg/`. No penalty weights are re-tuned: the λ values in
   `config.m` are used.

All settings for a run (files, period, penalty weights, λ grids) are in
`config/config.m`. To try a variant, change it there or override a field in
the script after `par = config()`. Delete `data/eua.mat` after new data.

## Folders
| Folder | Contents |
|---|---|
| `config/` | `config.m`: all settings |
| `scripts/` | `setup.m`: choose AMPL folder once; `runModel.m`: both steps and leave-one-out for every day; `tuneLambda.m`: choose λ₁, λ₂, λ_S (about 45 min); `runBootstrap.m`: reference method bootstrap, both steps and leave-one-out (about 1 min, no AMPL); `runDisc.m`: reference method discretized curve (Blomvall 2017), both steps and leave-one-out (about 10 min); `tuneLambdaDisc.m`: choose λ for the discretized method (about 2 h); `runDM.m`: Diebold-Mariano test, spline vs each reference method, per maturity/tenor band (saves `results/dm.mat` for `plotDM`); `robustDM.m`: robustness of the Diebold-Mariano evaluation for futures (Newey-West lags 5/10/20/40, improvement compared with half the bid-ask spread, influential days, half-years; saves `results/robustDM.mat` and `fig34_dm_spread.png`, bid/ask cached in `data/eua_bidask.mat`); `runLooOis.m`: OIS leave-one-out for the spline and the discretized curve in parallel over the days, stored as `errOis` in `results.mat`/`results_disc.mat` (about 5-10 min per method with 14 cores and AMPL on a local disk, many times longer from a network drive; `period = 'test'` or `only = 'spline'`/`'disc'` before running it); `exportResults.m`: every result as tables (data, chosen penalty weights from the tune files, in-sample fit, leave-one-out per maturity/year/month, Diebold-Mariano for all pairs, convenience yield statistics, curve shape and stability, example days) in `results/rapport/resultat.md` and `csv/` (about 1 min, no new estimation); `runReport.m`: `exportResults` and all evaluation and plotting scripts, with their console output saved in `results/rapport/logg/` |
| `plotting/` | `plotResults.m`: figures from the last run, PNG in `results/`, for the spline by default or for a reference method with `method = 'boot'` or `method = 'disc'` before running it (file names end in `_boot`/`_disc`); `plotMethods.m`: spline vs reference methods (curves for the example days, leave-one-out error on the test period per maturity for futures and per tenor for OIS; the OIS figure needs `par.looOis = true` in `runModel` and `runDisc`); `plotDM.m`: Diebold-Mariano, cumulative loss difference over the test period, alpha per maturity band and the spline's advantage in price ticks per band |
| `src/` | Functions, see below |
| `tests/` | Unit tests |
| `data/`, `results/`, `docs/`, `notes/` | Local only (gitignored) |

## Flow
```mermaid
flowchart LR
  xlsx[(data/*.xlsx)] --> getData --> runModel
  config[config.m] --> runModel & tuneLambda & plotResults
  runModel -- each day --> selectDay --> fitRateCurve --> fitConvYield --> looFutures
  runModel --> res[(results/results.mat)] --> plotResults
  tuneLambda --> looOis & looFutures
  getData --> runBootstrap -- each day --> bootRateCurve --> bootConvYield --> looFuturesBoot
  runBootstrap --> resBoot[(results/results_boot.mat)]
  getData --> runDisc -- each day --> fitRateCurveDisc --> fitConvYieldDisc --> looFuturesDisc
  runDisc --> resDisc[(results/results_disc.mat)]
  res & resBoot & resDisc --> plotMethods
  res & resBoot & resDisc --> runDM --> dm[(results/dm.mat)] --> plotDM
  res & resBoot & resDisc --> robustDM --> robust[(results/robustDM.mat)]
  res & resDisc --> runLooOis -- errOis --> res & resDisc
  res & resBoot & resDisc --> exportResults --> rapport[(results/rapport/resultat.md)]
  runReport --> exportResults & runDM & robustDM & plotMethods & plotResults
```

| Function (`src/`) | Purpose |
|---|---|
| `getData`, `loadData` | Excel (Workspace export) → `data` struct, cached in `data/eua.mat` |
| `selectDay`, `oisSchedule` | Instruments for one day, cleaning, OIS payment schedules (TARGET2) |
| `splineMatrices`, `splineIntegral`, `splineEval` | Spline: curvature `H`, continuity, `ξ → ∫₀ᵀ f`, evaluation |
| `fitRateCurve` + `rateSpline.mod`, `amplInit` | Step 1 in AMPL + IPOPT (run as a program) |
| `fitConvYield` | Step 2 (KKT system) |
| `looFutures`, `looOis` | Leave-one-out pricing errors |
| `bootRateCurve`, `bootConvYield`, `bootIntegral`, `bootEval` | Reference method: bootstrap with linear interpolation of `R` and `Q` (raw interpolation, Hagan & West), piecewise constant `f_r` and `f_q` |
| `looFuturesBoot`, `looOisBoot` | Leave-one-out pricing errors for the bootstrap |
| `fitRateCurveDisc` + `rateDisc.mod`, `discAmplInit`, `fitConvYieldDisc`, `discIntegral`, `discEval` | Reference method: one forward rate per day (Blomvall 2017, lab 5), same constraints and penalties as the spline; step 1 in AMPL + IPOPT, step 2 as a sparse KKT system |
| `looFuturesDisc`, `looOisDisc` | Leave-one-out pricing errors for the discretized curve |
| `dmMask`, `dmLossDiff`, `dieboldMariano`, `dmImprovement` | Evaluation: common mask for all methods, daily loss difference per band, Diebold–Mariano test with Newey–West (optional number of lags), improvement in the unit of the errors (e.g. €/t) |

**Data** (Google Drive): `EUA_Market_Data.xlsx` with ICE futures
(`Futures_YYYY`, field `SETTLE`), spot (`Spot`, block `ECEFDc1`) and expiry
dates (`QA_Contracts`); `ois.xlsx` with 17 €STR OIS tenors (1W–10Y, field
`MID`), same block layout, one block per tenor with the tenor in the RIC.

## Workflow
One branch per task, merged via pull request. One owner per file.
`git pull` before starting. Data goes to Google Drive, never to Git.
Code comments in Swedish, identifiers in English.
