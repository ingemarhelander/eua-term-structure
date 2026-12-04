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
Base implementation done and tested (`tests/`). Step 2 runs on real data
(May 2021 – Dec 2026, 1438 days, 13–19 ICE contracts per day). Waiting for
€STR OIS data for step 1; until then `main.m` runs step 2 with `R(T) = 0`.

## Files
```mermaid
flowchart TD
  xlsx[(data/*.xlsx)] --> loadData
  main[main.m] --> loadData
  main --> selectDay
  selectDay --> oisSchedule
  main --> amplInit
  main --> fitRateCurve
  main --> fitConvYield
  main --> looFutures
  main --> looOis
  looOis --> fitRateCurve
  looFutures --> fitConvYield
  fitRateCurve --> rateSpline[rateSpline.mod]
  fitRateCurve --> splineMatrices
  fitRateCurve --> splineIntegral
  fitConvYield --> splineMatrices
  fitConvYield --> splineIntegral
  main --> splineIntegral
  main --> splineEval
  main --> results[(results/)]
```

| File | Purpose |
|---|---|
| `main.m` | Settings, runs all steps, summary and figures |
| `src/loadData.m` | Excel (Workspace export) → `data` struct |
| `src/selectDay.m` | Instruments for one day, cleaning, maturities |
| `src/oisSchedule.m` | OIS payment dates and accrual periods |
| `src/splineMatrices.m` | Curvature matrix `H` and continuity constraints |
| `src/splineIntegral.m` | Linear map `ξ → ∫₀ᵀ f` |
| `src/splineEval.m` | Evaluate `f(τ)` (plots) |
| `src/fitRateCurve.m` + `rateSpline.mod` | Step 1 |
| `src/fitConvYield.m` | Step 2 |
| `src/looFutures.m` | Leave-one-out pricing errors for futures |
| `src/looOis.m` | Leave-one-out pricing errors for OIS |
| `src/amplInit.m` | Set up AMPL with IPOPT (run as a program, no Java needed) |
| `tests/` | Unit tests, run with `runtests('tests')` |

**Data** (Google Drive): `EUA_Market_Data.xlsx` with ICE futures
(`Futures_YYYY`, field `SETTLE`), spot (`Spot`, block `ECEFDc1`) and expiry
dates (`QA_Contracts`). €STR OIS in `ois.xlsx`, same block layout, one block
per tenor with the tenor in the RIC. Read once and cached in `data/eua.mat`.

## Plan
1. **Base implementation:** spline functions → step 2 (testable without
   real data) → data loading → step 1 → leave-one-out errors
2. **Penalty weights:** choose λ with leave-one-out on the training period
3. **Benchmarks:** bootstrap with interpolation, discretized method
   (Blomvall 2017, reuse `forwardRatesLS.mod` from lab 5)
4. **Evaluation:** OIS leave-one-out, Diebold–Mariano test, tables and figures

## Getting started
1. Clone the repo and download `data/` and `docs/` from the group's Google
   Drive (not in Git).
2. Point MATLAB to your AMPL folder (with `ampl` and `ipopt`), e.g. in
   `startup.m`: `setenv('AMPL_PATH', 'C:\...\AMPL')`.
3. Run `main.m` from the repo root. Delete `data/eua.mat` after new data.
4. Tests: `runtests('tests')` (AMPL tests are skipped without `AMPL_PATH`).

## Workflow
One branch per task, merged via pull request. One owner per file.
`git pull` before starting. Data goes to Google Drive, never to Git.
Code comments in Swedish, identifiers in English.
