# Weather inputs for the O&M LP: Rush Creek I & II (300 × Vestas V110-2.0 MW)

This folder turns the WIND Toolkit records in `../WRDB Data` (2007–2014, hourly) into a 52-week **reference year** of the weather-driven LP parameters, plus their year-to-year spread for sensitivity analysis. Every number is reproducible from two scripts.

| Symbol (Part 1 report) | Column / file | Meaning | Units |
|---|---|---|---|
| a_t | `a_t` | share of crew working hours (07:00–17:00) when a turbine can be climbed and worked on; turbine-weighted over the farm | fraction |
| e_t (full week) | `e_full` | energy a stopped turbine would have produced, all 168 h of the week | MWh / turbine-h |
| e_t (working hours) | `e_work` | same, 07:00–17:00 only | MWh / turbine-h |
| e_t (when crews can work) | `e_access` | same, only working hours that are also accessible (when on-site downtime can actually happen) | MWh / turbine-h |
| — | `*_net` | the three e columns × 0.827 (net/gross ratio calibrated to Rush Creek's reported output) | MWh / turbine-h |
| b_t | `b_t` | share of working hours suitable for blade inspection (rope access / drone + lightning-protection test) | fraction |
| W_k (blade task) | `W_blade` | 1 if b_t ≥ 0.5, i.e. the week is admissible for blade inspection | 0/1 |
| — | `*_sd` | inter-annual standard deviation of the weekly value (8 years) | same as column |

## Files

| File | What it is |
|---|---|
| **`lp_weekly_inputs.csv`** | **Main LP file**: one row per week t = 1…52 with all parameters above. |
| `lp_weekly_inputs.json` | The same values as dictionaries `{parameter: {week: value}}`, plus `meta` (all assumptions, gross capacity factor, net/gross ratio, list of blade weeks). |
| `weekly_by_year.csv` | The same weekly parameters for each year 2007–2014 separately: eight historical scenarios to re-run the LP on. |
| `weekly_stats_long.csv` | Per metric and week: mean, std, var, min, p10, p90, max across the 8 years. |
| `sensitivity_access_limits.csv` | a_t for hub-height wind limits of 10, 12, 15, 18 and 20 m/s, and the blade-week sets W_blade for b_t thresholds of 0.4, 0.5 and 0.6. |
| `weekly_diagnostics.csv` | Why access is lost each week (wind, precipitation, icing, cold), mean hub wind, air density, temperature, precipitation, and the RC1 / RC2 split. |
| `power_curve_V110-2.0MW.csv` | V110-2.0 MW power curve, 0.5 m/s bins, at 1.225 kg/m³ (digitized; see below). |
| `site_weights.csv` | Every WIND Toolkit point, its plant (RC1, RC2, gen-tie), turbine weight, and nearest precipitation point. |
| `qa_report.txt` | Checks and validation numbers from the last run. |
| `weekly_profiles.png` | Chart of e_t, a_t and b_t with ±1 SD bands, ready for slides. |
| `prepare_weather_inputs.py`, `digitize_power_curve.py`, `plot_weekly_profiles.py` | The scripts. |
| `storm_evt.py` → `storm_evt.json`, `storm_events.csv` | Storm extremes for the LP storm sensitivity: farm-mean hourly hub wind, peaks over the 98th percentile (15.5 m/s) declustered with 48 h runs (180 storms, 22.5/yr). Generalized Pareto fit ξ = −0.14, σ = 2.59 m/s, return levels with a by-year bootstrap, seasonal storm rate per week, and the Klawa–Ulbrich damage index (v/u − 1)³ per storm. Used by `../LP Model/run_storm_sensitivity.py`. |

## How to use it in the LP

```python
import json
W = json.load(open("Weather Inputs/lp_weekly_inputs.json"))
T = range(1, 53)
a   = {t: W["a_t"][str(t)] for t in T}           # C4, C5
e_d = {t: W["e_access_net"][str(t)] for t in T}  # objective: inspection and repair downtime (d_k, d_m)
e_b = {t: W["e_full_net"][str(t)] for t in T}    # objective: backlog downtime (tau = 168 h)
Wblade = [t for t in T if W["W_blade"][str(t)] == 1]   # C2 for the blade-inspection task
```
(or `pandas.read_csv("lp_weekly_inputs.csv", index_col="week")`).

Recommended pairing:
- **On-site downtime (d_k, and the hands-on part of d_m) → `e_access`.** A turbine is only stopped for an inspection when the crew can reach it, and access requires lower wind, so the energy lost per hour of planned downtime is lower than the weekly average. In summer it is about 40% lower (0.39 vs 0.66 MWh in week 31), because the strongest winds here come at night.
- **Backlog downtime (τ = 168 h per turbine-week) and waiting for a response → `e_full`.** That downtime runs around the clock.
- **Base case: the `_net` columns.** The gross columns are the high case. Net/gross = 0.827 comes from Rush Creek's actual output (see Validation). It includes some availability loss, so it slightly understates the lost energy of a single stop; the gross columns bound it from above.
- **Blade windows.** `W_blade` implements C2 as written. If you'd rather not have a hard on/off set, an alternative is a weekly capacity cap, `l_blade · y_blade,t ≤ b_t · H_eff · n_tech`, which uses b_t directly.

Compared with the Part 1 placeholders (a_t = 0.85, e_t = 1.55 for a 3.3 MW turbine): the reference-year means are **a_t = 0.897**, **e_full = 0.940 gross / 0.778 net**, and **e_access = 0.720 gross / 0.595 net** MWh per turbine-hour.

### Sensitivity analysis
- **Year-to-year weather:** solve the LP once per year in `weekly_by_year.csv` (8 scenarios), or use mean ± 1 SD / p10–p90 from `weekly_stats_long.csv`. The inter-annual SD of a weekly value averages 0.10 for a_t, 0.21 MWh for e_full and 0.15 for b_t. Individual weeks vary much more than the annual mean (annual gross CF only ranges 0.43–0.49).
- **Access threshold:** `sensitivity_access_limits.csv`. Mean a_t is 0.774 / 0.847 / 0.897 / 0.915 / 0.920 at 10 / 12 / 15 / 18 / 20 m/s.
- **Blade-window threshold:** 50 / 42 / 39 admissible weeks at b_t ≥ 0.4 / 0.5 / 0.6. At 0.6 the window is the contiguous block of weeks 10–48. At the 0.5 base it adds weeks 3, 9 and 50.

## Method

1. **Sites and weights.** The 76 WIND Toolkit points split by longitude into the west polygon, RC1 (40 points, 200 turbines), the east polygon, RC2 (27 points, 100 turbines), and 9 points along the gen-tie line between them, which get weight 0 because there are no turbines there. Each RC1 point stands for 5 turbines and each RC2 point for 3.7, so farm values are turbine-weighted. Each point takes precipitation from the nearest of the 28 WTK-LED points (all within 4.9 km).
2. **Precipitation.** The WTK-LED "precipitation 0m" channel is a **running total in mm** (UTC), not an hourly rate. It also has small hour-to-hour dips, one-hour dropouts (e.g. to 0 on 2012-12-01 and straight back) and a few downward re-bases. Hourly amounts are taken as new highs of the running total. A persistent drop of more than 3 mm restarts the count. The series is then shifted to local standard time (UTC−7) to match the wind data. Summing only the positive hour-to-hour changes would have overstated 2012 rainfall 2.3× (906 vs 394 mm).
3. **Hub-height wind.** The power law from 100 m to the 80 m hub: v₈₀ = v₁₀₀ · (80/100)^0.14 = 0.969 · v₁₀₀. The exponent 0.14 is the open, low-vegetation value; NREL uses the same value for its land-based reference site.
4. **Air density.** Pressure is carried down 20 m hydrostatically, and ρ = p / (R_d·T) with the WTK temperature (mean 1.005 kg/m³; RC1 0.997, RC2 1.023). Following IEC 61400-12-1 for pitch-regulated turbines, the wind speed is normalised, v_n = v₈₀ · (ρ/1.225)^(1/3), before reading the 1.225 kg/m³ power curve. At this altitude that lowers the effective wind speed by about 6%, and partial-load output by up to about 18% (in proportion to ρ/1.225). Output at rated power is unaffected.
5. **Power.** P = power curve(v_n). The turbine stops at a hub wind of 20 m/s and restarts below 18 m/s (hysteresis on the actual, not normalised, wind), and also stops below −20 °C (the standard-temperature V110 limit).
6. **Access, hour by hour, per point.** An hour is **accessible** unless any of these holds:
   - hub wind > 15 m/s;
   - precipitation ≥ 7.6 mm/h (heavy rain, a thunderstorm / lightning proxy);
   - the local day has ≥ 10 mm of precipitation (a heavy-precipitation day: unpaved access roads and storms close the whole day);
   - temperature < −20 °C;
   - ice risk: precipitation ≥ 0.1 mm/h at ≤ 0 °C, with the hazard held for 12 h afterwards unless the air warms above +2 °C.

   An hour is **blade-suitable** if it is accessible *and* wind ≤ 12 m/s, there is no measurable precipitation (< 0.1 mm/h) and the temperature is ≥ 0 °C.
7. **Weeks.** Week t covers days 7(t−1)+1 … 7t of each year. Dec 31 joins week 52, which has 8 days. The source has no Feb 29 rows, so the days line up across years. Working hours are 07:00–17:00 local standard time, all seven days.
8. **Reference year and spread.** Each parameter is computed per year and week. The reference value is the 8-year mean (for e_access, the pooled ratio over all 8 years), and the spread is the SD, variance and percentiles across the 8 years.

## Assumptions and sources

| Input | Value | Source / justification |
|---|---|---|
| Farm, turbine, hub height | 300 × V110-2.0 MW at 80 m; RC1 200, RC2 100 | Research doc (Leidos evaluator report, Zawacki testimony) |
| Power curve | digitized, table in `power_curve_V110-2.0MW.csv` | Vestas V110-2.0 MW brochure ("Mode 0, 1.225 kg/m³, hub height"), as reproduced in EDP's Arkwright Summit application, Exhibit 7. The curve is a vector path in the PDF, so its control points were read exactly; the axis calibration reproduces the 2,000 kW plateau to 0.04 kW |
| Cut-in / cut-out / re-cut-in | 3 / 20 / 18 m/s | Vestas General Specification 0051-0155 V01 (2016-06-28), Table 5-3 |
| Operating temperature | −20 °C to +40 °C (standard); −30 °C low-temperature variant | Vestas 0051-0155, Table 5-3 |
| Shear exponent | 0.14 | Low-vegetation power law; NREL *Cost of Wind Energy Review: 2024 Edition*, reference land-based site (`Literature/`) |
| Density correction | v·(ρ/ρ₀)^(1/3) | IEC 61400-12-1 normalisation for pitch-regulated turbines |
| Access wind limit | 15 m/s base; 12–20 m/s sensitivity | Industry guidance places turbine maintenance work at 12–20 m/s depending on the task, nacelle access up to 20 m/s (Industry Insider, "Working as a wind turbine technician"). 15 m/s is the midpoint; 12 and 20 are the bounds |
| Blade wind limit | 12 m/s | AEE (Spanish Wind Energy Association) guide to vertical (rope-access) work on wind turbines: 12 m/s maximum |
| Heavy rain rate | 7.6 mm/h | AMS Glossary of Meteorology: "heavy rain" is > 7.6 mm/h |
| Heavy precipitation day | 10 mm/day | ETCCDI climate index R10mm |
| Icing rule, cold limit, blade ≥ 0 °C, 12 h ice persistence | as listed | **Engineering assumptions** (ice-throw hazard near iced turbines; the cold limit matches the turbine's own limit). Not taken from a source; vary them in `CFG` |
| Blade-window threshold | b_t ≥ 0.5 | **Assumption**, set before seeing results; 0.4 and 0.6 are in the sensitivity file |
| Net/gross | 0.827 | Rush Creek reported net CF 38.9% (2019–2021 average of EIA generation, via Wikipedia) ÷ modeled gross CF 47.0% |

## Validation (see `qa_report.txt`)

- **Power curve vs. Vestas's own AEP chart** (Rayleigh, 1.225 kg/m³, 0% losses): 6,399 / 7,303 / 8,130 / 8,868 MWh at 6.0 / 6.5 / 7.0 / 7.5 m/s, against the brochure's 6,474 / 7,347 / 8,182 / 8,944 MWh, i.e. −1.2% to −0.6%.
- **Farm output vs. reality.** The modeled gross CF is 47.0% (by year: 0.43–0.49). Rush Creek's reported net CF is 38.9%, which implies 17.3% total losses, in line with the 18.8% total losses on NREL's 2024 reference land-based site. This checks the whole chain: data, shear, density, power curve and weighting.
- **Hour bookkeeping.** 70,080 hours per point, no missing values. The hour-weighted mean of the weekly e_full equals the hourly mean exactly. All fractions are in [0, 1], and all e ≤ 2 MWh.
- **Precipitation.** 483 mm/yr after de-accumulation (365–592 by year), 12.8 heavy-precipitation days per year.

## Caveats

- **Model data, not measurements.** WIND Toolkit and WTK-LED are WRF model outputs. Values are hourly snapshots, while the turbine's limits are 10-minute means, and there are no gusts. Gusts would make the access limits bind somewhat more often than shown.
- **Precipitation may run wet.** Model precipitation can be biased. If anyone asks, check the annual total against a nearby NOAA station normal. The timing of wet days matters more here than the total.
- **No humidity channel.** Density is computed for dry air (under 1% effect).
- **One shear exponent for all hours.** Real shear is higher on stable nights, so night-time 80 m wind (and hence e_full) may be slightly overstated. The WIND Toolkit also offers an 80 m channel, which would remove the shear assumption entirely.
- **Wake losses are not modeled turbine by turbine.** They are folded into the net/gross ratio.
- **Weather years differ from the operating year.** The 2007–2014 weather stands in for operating year 4 (2022).
- **Elevations.** The WTK pressure puts the west plant (RC1, Elbert County) at about 1,790 m and the east plant (RC2) at about 1,550 m. The research doc lists RC1 at 1,607 m and RC2 at 1,819 m, which looks swapped. Worth checking against the Leidos report before quoting it.
- **Farm size.** All parameters here are **per turbine**, so they hold for any farm size. The LP that uses them, rescaled to the full 300-turbine farm, is in `../LP Model/`.

## Reproduce

```
python digitize_power_curve.py      # writes power_curve_V110-2.0MW.csv, prints the AEP check
python prepare_weather_inputs.py    # ~10 s; writes all CSV/JSON and qa_report.txt
python plot_weekly_profiles.py      # writes weekly_profiles.png
python storm_evt.py                 # ~15 s; storm POT/GPD model -> storm_evt.json, storm_events.csv (needs SciPy)
```
Needs pandas, numpy and matplotlib (the Python 3.13 install at `AppData/Local/Programs/Python/Python313` has them). Every threshold is in the `CFG` dictionary at the top of `prepare_weather_inputs.py`, and the JSON `meta.config` records the values used.

## References

- C. Draxl, B.-M. Hodge, A. Clifton, J. McCaa, "The Wind Integration National Dataset (WIND) Toolkit," *Applied Energy* 151 (2015) 355–366. Data: NLR Wind Resource Database, https://wrdb.nlr.gov/data-viewer (WIND Toolkit and WTK-LED Climate).
- Vestas Wind Systems, *General Specification 2.0/2.2 MW V100/110 50/60 Hz*, Doc. 0051-0155 V01, 2016-06-28. https://www.reunion.gouv.fr/contenu/telechargement/17433/157214/file/annexe1_docstandardv100-110.pdf
- Vestas V110-2.0 MW brochure, reproduced in EDP Renewables, Arkwright Summit Wind Farm Application, Exhibit 7 "Drawings and Specifications for Vestas V-110 Turbine." https://www.edp.com/sites/default/files/document/2025-04/Arkwright-Summit-ArkwrightApplication_Exhibit7_DrawingsandSpecificationsforVestasV110.pdf
- T. Stehly, P. Duffy, D. Mulas Hernando, *Cost of Wind Energy Review: 2024 Edition*, NREL/PR-5000-91775 (shear exponent 0.14; total losses 18.8%).
- "Rush Creek Wind Project," Wikipedia (annual net generation 2019–2021 from EIA). https://en.wikipedia.org/wiki/Rush_Creek_Wind_Project. EIA plant ID 60619; confirm against EIA-923 for the final report.
- Asociación Empresarial Eólica, *Guide to vertical work (rope access) on wind turbines*. https://www.aeeolica.es/wp-content/uploads/2014/03/A5_GUIA_TRABAJOS_VERTICALES-INGLES.pdf
- "Working as a wind turbine technician: how to minimise risks," Industry Insider. https://industryinsider.eu/energy-utilities/working-as-a-wind-turbine-technician/
- IEC 61400-12-1, *Power performance measurements of electricity producing wind turbines* (air-density normalisation).
- American Meteorological Society, *Glossary of Meteorology*, "Rain" (intensity classes).
- ETCCDI, *Climate change indices* (R10mm, heavy-precipitation days).
