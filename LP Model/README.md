# O&M LP: Rush Creek I & II (300 × Vestas V110-2.0 MW), operating year 4

The Part 1 milestone LP rescaled to 300 turbines (600 MW) and wired to the weekly weather inputs in
`../Weather Inputs/`. Every number lives in a data file; the scripts hold no inputs.

## Run

```
pip install -r requirements.txt
python run_baseline.py          # baseline: reference-year weather, n_tech from data/scalars.csv
python run_crew_sweep.py 30     # n_tech = 1..30: Z*(n), overtime, backlog, V(n), actual savings
python run_weather_years.py     # one solve per weather year 2007-2014
```

`run_baseline.py` stops with an error if any verification check fails (C1–C5 by hand, objective
recomputed from the solution, hour bookkeeping, HiGHS vs CBC).

PuLP must be 3.x: PuLP 4 replaced the classic modelling API and no longer bundles CBC. HiGHS comes
from `highspy`; the model falls back to CBC if HiGHS is missing.

## Files

| File | What it holds |
|---|---|
| `data/scalars.csv` | every scalar input with units, status (sourced / derived / placeholder / assumption) and source |
| `data/tasks.csv` | the four year-4 inspection tasks: N_k, l_k, d_k, weather window |
| `om_lp.py` | `load_inputs`, `build_model` (named constraints `C1_k`, `C2_k_t`, `C3_t`, `C3_end`, `C4_t`, `C5_t`), `solve`, `extract`, `weekly_for_year` |
| `run_baseline.py`, `run_crew_sweep.py`, `run_weather_years.py` | the runs above |
| `results/baseline_budget.csv` | budget line items ($/yr), split into Z* and C0, cash and lost revenue |
| `results/baseline_schedule.csv` | per week: y_k,t, r_t, b_t, o_t, hours, capacity, C4 slack, shadow prices of C3, C4, C5, cost terms |
| `results/baseline_summary.json`, `results/baseline_report.txt` | totals, derived inputs, checks |
| `results/crew_sweep.csv`, `results/weather_years.csv` | sweep and weather-year tables |

## Weather columns used

| LP parameter | Column of `lp_weekly_inputs.csv` |
|---|---|
| a_t (C4, C5) | `a_t` |
| e^dn_t, inspection and repair downtime (d_k, d_m) | `e_access_net` |
| e^bk_t, backlog downtime (τ = 168 h) | `e_full_net` |
| W_k for the blade task (C2) | `W_blade` |

Change the column constants at the top of `om_lp.py` for the gross (high) case. Shadow prices are
PuLP's `constraint.pi`: C4 and C5 duals are ≤ 0 in this minimisation; V(n) uses their absolute values.

Baseline results, the formulation and the full assumptions list are in the Group 9 doc
"Rush Creek O&M Baseline: Budget, LP Formulation and Assumptions".
