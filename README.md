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
Framework in place: `main.m` and documented function stubs in `src/`.
Nothing is implemented yet.

## Files
```mermaid
flowchart TD
  xlsx[(data/eua.xlsx)] --> loadData
  main[main.m] --> loadData
  main --> selectDay
  selectDay --> oisSchedule
  main --> amplInit
  main --> fitRateCurve
  main --> fitConvYield
  main --> looFutures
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
| `src/loadData.m` | Excel (Refinitiv export) → `data` struct |
| `src/selectDay.m` | Instruments for one day, cleaning, maturities |
| `src/oisSchedule.m` | OIS payment dates and accrual periods |
| `src/splineMatrices.m` | Curvature matrix `H` and continuity constraints |
| `src/splineIntegral.m` | Linear map `ξ → ∫₀ᵀ f` |
| `src/splineEval.m` | Evaluate `f(τ)` (plots) |
| `src/fitRateCurve.m` + `rateSpline.mod` | Step 1 |
| `src/fitConvYield.m` | Step 2 |
| `src/looFutures.m` | Leave-one-out pricing errors for futures |
| `src/amplInit.m` | Start AMPL with IPOPT |

Expected Excel layout (`data/eua.xlsx`): sheets `OIS`, `Futures`, `Spot`,
`Expiry` (see `loadData.m`).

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
2. Set `par.amplPath` in `main.m` to your AMPL folder.
3. Run `main.m` from the repo root.

## Workflow
One branch per task, merged via pull request. One owner per file.
`git pull` before starting. Data goes to Google Drive, never to Git.
Code comments in Swedish, identifiers in English.
