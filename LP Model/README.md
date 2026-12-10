# O&M LP: Rush Creek I & II (300 × Vestas V110-2.0 MW), operating year 4

The Part 1 milestone LP rescaled to 300 turbines (600 MW) and wired to the weekly weather inputs in
`../Weather Inputs/`. Every number lives in a data file; the scripts hold no inputs.

## Run

```
pip install -r requirements.txt
python run_baseline.py          # baseline: reference-year weather, n_tech from data/scalars.csv
python run_crew_sweep.py 30     # n_tech = 1..30: Z*(n), overtime, backlog, V(n), actual savings
python run_weather_years.py     # one solve per weather year 2007-2014
python run_storm_sensitivity.py # storm-clustered failures: E[V(n)], cost-optimal crew, return periods (~3 min)
python plot_storm_sensitivity.py
```
`run_storm_sensitivity.py` needs `../Weather Inputs/storm_evt.json` (run `storm_evt.py` there first) and SciPy.

`run_baseline.py` stops with an error if any verification check fails (C1–C5 by hand, objective
recomputed from the solution, hour bookkeeping, HiGHS vs CBC).

PuLP must be 3.x: PuLP 4 replaced the classic modelling API and no longer bundles CBC. HiGHS comes
from `highspy`; the model falls back to CBC if HiGHS is missing.

## Files

| File | What it holds |
|---|---|
| `data/scalars.csv` | every scalar input with units, status (sourced / derived / placeholder / assumption) and source |
| `data/tasks.csv` | the four year-4 inspection tasks: N_k, crew_k, t_k, weather window (l_k and d_k are computed) |
| `om_lp.py` | `load_inputs`, `build_model` (named constraints `C1_k`, `C2_k_t`, `C3_t`, `C3_end`, `C4_t`, `C5_t`), `solve`, `extract`, `weekly_for_year` |
| `run_baseline.py`, `run_crew_sweep.py`, `run_weather_years.py` | the runs above |
| `run_storm_sensitivity.py`, `plot_storm_sensitivity.py` | storm sensitivity (below) and its four figures |
| `results/baseline_budget.csv` | budget line items ($/yr), split into Z* and C0, cash and lost revenue |
| `results/baseline_schedule.csv` | per week: y_k,t, r_t, b_t, o_t, hours, capacity, C4 slack, shadow prices of C3, C4, C5, cost terms |
| `results/baseline_summary.json`, `results/baseline_report.txt` | totals, derived inputs, checks |
| `results/crew_sweep.csv`, `results/weather_years.csv` | sweep and weather-year tables |
| `results/storm_sensitivity_summary.csv` | one row per policy × storm share: cost-optimal crew, E[V(n)] at the smallest feasible n and n = 10, 15, 20, 25, return periods |
| `results/storm_sensitivity_by_n.csv` | per policy × share × n: E[Z*], E[V], V percentiles, E[saving], P(infeasible), P(backlog year), overtime, backlog |
| `results/storm_return_periods.csv`, `results/storm_arrival_stats.csv` | design-storm crews and failures per T-year storm; weekly arrival CV, dispersion, peak weeks |
| `results/storm_mc_years.csv.gz`, `results/storm_sensitivity_report.txt` | every simulated year × n; printed report with checks |
| `results/storm_*.png` | return levels, storm week vs crew capacity, E[V(n)] vs n, E[V(n)] vs storm share |

## Crews and time per visit

Every visit (an inspection task k or a minor repair m) is sent a whole crew of c technicians,
c ≥ n_min = 2. It takes t hours at the turbine, from arrival to departure. `om_lp.crews_and_times`
turns these into the LP coefficients:

    t_eff = max(t, t_floor)      l = c × t_eff technician-hours      d = t_eff turbine downtime hours

t_floor is the shortest visit possible: stop the turbine, lock out, climb, descend and restart.
No visit can be shorter, however small the job. It is a bound on the parameters, not an LP
constraint, because l and d are coefficients. The loader refuses a crew that is not a whole number
or is below n_min. `run_baseline.py` checks all three rules.

| Input | Value | Source |
|---|---|---|
| crew_m (minor repair) | 3 | mean 2.8 technicians per spare-part failure visit, Walgern 2025 thesis Table 17 (offshore; subsystem means 1.9–3.5). Carroll et al. 2016 Table 2 gives 2.61 for minor repairs. Rounded up to a whole crew |
| t_m | 2.7 h | mean time at the turbine per spare-part failure visit, same table. It excludes travel and waiting |
| crew_k (each inspection) | 3 | mean 2.5 technicians per preventive-maintenance visit (Walgern), rounded up |
| t_k | 3.8 h | mean technician presence per preventive-maintenance visit (Walgern) |
| n_min | 2 | GWO: work in teams of at least two competent persons. NATE: at least two climber/rescuers per climbing team |
| t_floor | 0.70 h (42 min) | stop 2 min + lockout and rotor lock 15 min + 80 m ladder climb 9 min (Portsmouth climbing study, scaled) + descent 6 min + restart 10 min. Only the climb is sourced; the others are estimates (see `scalars.csv`) |

The floor does not bind with these inputs. Walgern's times run from arrival to departure, so they
already include the stop, climb and restart, and 2.7 h and 3.8 h are both above 0.70 h. It binds
if a shorter task time is entered, e.g. Walgern's 1.5 h for corrective visits that use no spare
parts.

Whole crews change the workload. With crew sizes (repair, inspection) the baseline at
n_tech = 25 gives:

| Crews | l_m | l_k | Work (tech-h/yr) | Z* | Smallest feasible n | Cost-optimal n |
|---|---|---|---|---|---|---|
| 2.8 / 2.5 (before this change) | 7.56 | 9.5 | 19,117 | $109,653 | 7 | 10 |
| 2 / 2 | 5.4 | 7.6 | 14,603 | $105,656 | 6 | 8 |
| 3 / 2 | 8.1 | 7.6 | 17,345 | $106,626 | 7 | 9 |
| **3 / 3 (current)** | **8.1** | **11.4** | **21,905** | **$112,650** | **8** | **11** |
| 4 / 3 | 10.8 | 11.4 | 24,647 | $113,714 | 9 | 13 |
| 4 / 4 | 10.8 | 15.2 | 29,207 | $118,121 | 11 | 15 |

The LP still pools labour as technician-hours. With crews of 3, 25 technicians make 8 crews and one
spare, so the pooled capacity overstates the crews' capacity by up to one technician (4% at 25).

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

## Storm sensitivity: bursty minor failures and return periods

The baseline receives φ = 19.5 minor failures every week, so a small crew never meets a surge. In
`run_storm_sensitivity.py` a share **s** of the 1,015 minor failures per year (the *storm share*)
arrives in storm bursts instead; the expected annual total stays 1,015 at every s.

- **Storms** come from the peaks-over-threshold model in `../Weather Inputs/storm_evt.json`.
  It finds 22.5 storms per year above the 98th-percentile farm-mean hub wind (u = 15.5 m/s), with
  seasonal timing. The peak excess follows a generalized Pareto distribution, ξ = −0.14 and
  σ = 2.59 m/s. The 1-, 10- and 100-year storm peaks are 22.0, 25.2 and 27.6 m/s.
- **Damage per storm** ∝ (v_peak/u − 1)³, the Klawa and Ulbrich (2003) storm-loss index. It is
  scaled so storms carry s × 1,015 failures per year on average, with Poisson noise per storm.
  Background failures are Poisson((1 − s) φ) per week. s = 0 is pure Poisson noise.
- **LP**: the same model, with weekly arrivals φ_t in C3 and a cyclic year (b_0 = b_52). With
  constant arrivals the cyclic year gives the same Z* as the baseline. It is solved for n = 8..40
  (from the smallest crew that finishes the constant-arrival year, found by the script)
  on 2,000 sampled years per level, with common random numbers across levels. A matrix version
  in HiGHS reproduces the PuLP model to $0.00; the run checks this at the start.
- **Two policies.** *hindsight*: the LP sees the whole year. *no_advance*: inspections may slip
  behind the constant-arrival plan but never run ahead of it, so the crew cannot clear work early
  because a storm is coming. Results agree to within one technician. The table uses no_advance.
- **Return period of a crew**: the return period of the storm whose failures exceed what n
  technicians can repair in its week (full overtime, inspections deferred). The share of
  simulated LP years with any backlog confirms it: 6.6 vs 7.1 yr at s = 0.2, n = 25.

Numbers below use whole crews of 3 (8.1 tech-h per repair, 11.4 per inspection; see "Crews and
time per visit").

| Storm share s | Weekly CV | Failures in the 10-yr storm | Cost-optimal crew | E[V(25)] | 25 techs overwhelmed every | Extra expected cost of 25 over the optimum |
|---|---|---|---|---|---|---|
| constant (baseline) | 0 | — | 11 | $694 | never | $0.80M/yr |
| 0 (Poisson) | 0.23 | — | 11 | $599 | never | $0.79M/yr |
| 0.1 | 0.50 | 85 | 12 | $1,321 | 64 yr | $0.74M/yr |
| 0.2 | 0.92 | 169 | 13 | $6,790 | 7.1 yr | $0.51M/yr |
| 0.3 | 1.35 | 254 | 16 | $18,630 | 3.0 yr | $0.24M/yr |
| 0.4 | 1.79 | 338 | 21 | $36,160 | 1.85 yr | $0.06M/yr |
| 0.5 | 2.23 | 423 | 25 | $59,518 | 1.33 yr | $0 (25 is the optimum) |
| 0.6 | 2.67 | 507 | 29 | $88,975 | 1.05 yr | $0.05M/yr |

Findings:
1. **Variability raises the value of a technician sharply.** E[V(25)] rises from $694 to $60k
   at s = 0.5 and crosses the wage W = $62,580 at s ≈ 0.51. E[V(15)] crosses W at s ≈ 0.26.
2. **The cost-optimal crew is overwhelmed by about the 1.3–1.6-year storm.** For s ≥ 0.2 this
   holds at every share (1.60, 1.31, 1.38, 1.33, 1.31 yr at s = 0.2 … 0.6). Past that point,
   overtime plus backlog is cheaper than another salary. This is the newsvendor critical fractile
   in return-period form. It depends on π, W and the backlog charge.
3. **25 technicians is a reliability standard, not a cost optimum.** It is the crew that repairs
   the T-year storm within its week when s = 0.23 / 0.17 / 0.13 / 0.11 / 0.09 for
   T = 5 / 10 / 25 / 50 / 100 yr. A "1-in-10-year storm" standard therefore implies about
   25 technicians if one-sixth of minor failures come in storms (29 at s = 0.2). At s = 0.2 the
   25-technician crew costs about $0.51M/yr in expectation over the cost-optimal 13.
4. **8 technicians only works when failures arrive like clockwork.** With Poisson arrivals, 8
   cannot finish the year's work in 3% of years and carries a backlog in 90% of years. With
   storms (s ≥ 0.1) it fails in 18–36% of years. The smallest crew that always finishes is 9 to
   19, depending on s.
5. **The value sits in the tail.** At s = 0.2 the median-year V(25) is $530, the mean is $6,790
   and the 90th percentile is $26,700. A typical year makes 25 look overstaffed; the storm years
   are what pay for it.

Caveats: s is not measured. No Rush Creek failure log is available. Wilson and McMillan (2013)
find that failure rates rise with daily wind speed (40–61% higher under offshore wind regimes in
their model), and we treat s = 0.1–0.3 as the plausible band.
Above s ≈ 0.35 the 10-year storm brings more than one minor failure per turbine, which is hard
to defend. Storm damage scales linearly with s and is not capped at the turbine count. The storms
are hourly, farm-mean model winds: there are no gusts, and convective summer storms, hail and
lightning are missing. Return levels beyond the 8-year record are extrapolation (90% CI for the
100-year peak: 25.1–31.0 m/s). Access in storm weeks uses the climatological a_t. The LP has no
contractor or mutual-aid option. π = $30/MWh excludes the PTC, so a higher π would raise the value
of technicians in storms.
