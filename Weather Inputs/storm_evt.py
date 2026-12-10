"""
Storm extremes at Rush Creek: peaks-over-threshold (POT) fit of hub-height wind, 2007-2014.

Builds the storm model that run_storm_sensitivity.py (in ../LP Model) uses to make minor-failure
arrivals bursty instead of constant.

Steps
1. Farm wind: hourly wind at 100 m from the 76 WIND Toolkit points, scaled to the 80 m hub with the
   same power law as prepare_weather_inputs.py, then turbine-weighted (site_weights.csv) into one
   farm series of 70,080 hours.
2. Threshold u = 98th percentile of that series (the v98 of Klawa and Ulbrich's storm-loss index).
3. Declustering (runs method): exceedances less than RUN_H hours apart form one storm; the storm's
   severity is its peak hourly wind.
4. Generalized Pareto distribution (GPD) fitted by maximum likelihood to the peak excesses Y = v - u.
   Storm rate lambda = storms per year. Return level of the T-year storm:
       x_T = u + sigma/xi * ((lambda T)^xi - 1)       (xi != 0)
   with 90% intervals from a bootstrap that resamples whole years.
5. Damage index per storm (Klawa and Ulbrich 2003): I = (v_peak/u - 1)^3 = (Y/u)^3.
   The LP script scales it to minor failures per storm.
6. Seasonality: storms per week of the year, smoothed with a circular Gaussian kernel.

Outputs (this folder): storm_events.csv, storm_evt.json.
Run:  python storm_evt.py      (~30 s, reads 608 files)
"""
from __future__ import annotations

import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
WTK_DIR = HERE.parent / "WRDB Data" / "WIND Toolkit" / "fe7767c357475eaa7c01ae40677dd164"
YEARS = list(range(2007, 2015))
H_YR = 8760

CFG = {
    "hub_height_m": 80.0,
    "measurement_height_m": 100.0,
    "shear_exponent_alpha": 0.14,          # same as prepare_weather_inputs.py
    "threshold_quantile": 0.98,            # u = v98 (Klawa and Ulbrich 2003)
    "threshold_sensitivity": [0.97, 0.98, 0.99, 0.995],
    "run_h": 48,                           # storms closer than 48 h are one event
    "season_kernel_weeks": 2.0,            # SD of the circular smoothing kernel
    "bootstrap_reps": 2000,
    "return_periods_yr": [1, 2, 5, 10, 25, 50, 100],
    "seed": 20261210,
}


# ----------------------------------------------------------------------------- data
def farm_wind() -> pd.DataFrame:
    sites = pd.read_csv(HERE / "site_weights.csv")
    sites = sites[sites["turbines_represented"] > 0].copy()
    sites["weight"] = sites["turbines_represented"] / sites["turbines_represented"].sum()  # CSV weights are rounded
    shear = (CFG["hub_height_m"] / CFG["measurement_height_m"]) ** CFG["shear_exponent_alpha"]
    v = np.zeros(H_YR * len(YEARS))
    for s in sites.itertuples():
        files = sorted(glob.glob(str(WTK_DIR / f"{s.wtk_site}_*.csv")))
        assert len(files) == len(YEARS), f"site {s.wtk_site}: {len(files)} files"
        v100 = np.concatenate([pd.read_csv(f, skiprows=1)["wind speed at 100m (m/s)"].to_numpy(float)
                               for f in files])
        v += s.weight * v100 * shear
    assert abs(sites["weight"].sum() - 1) < 1e-6
    i = np.arange(len(v))
    hoy = i % H_YR
    return pd.DataFrame({
        "year": np.array(YEARS)[i // H_YR],
        "hour_of_year": hoy,
        "week": np.minimum(hoy // 24 // 7, 51) + 1,       # same week rule as the LP inputs
        "v_hub": v,
    })


def decluster(v: np.ndarray, u: float, run_h: int) -> list[tuple[int, int, int]]:
    """Runs declustering. Returns (start, end, peak_index) per cluster."""
    exc = np.flatnonzero(v > u)
    if len(exc) == 0:
        return []
    out, start, prev = [], exc[0], exc[0]
    for j in exc[1:]:
        if j - prev > run_h:
            seg = np.arange(start, prev + 1)
            out.append((start, prev, int(seg[np.argmax(v[seg])])))
            start = j
        prev = j
    seg = np.arange(start, prev + 1)
    out.append((start, prev, int(seg[np.argmax(v[seg])])))
    return out


def storms(df: pd.DataFrame, u: float) -> pd.DataFrame:
    v = df["v_hub"].to_numpy()
    rows = []
    for a, b, p in decluster(v, u, CFG["run_h"]):
        rows.append({"year": int(df["year"].iat[p]), "week": int(df["week"].iat[p]),
                     "peak_hour_of_year": int(df["hour_of_year"].iat[p]),
                     "v_peak": float(v[p]), "excess": float(v[p] - u),
                     "hours_above_u": int((v[a:b + 1] > u).sum()), "span_h": int(b - a + 1)})
    ev = pd.DataFrame(rows)
    ev["damage_index_KU"] = (ev["v_peak"] / u - 1.0) ** 3
    return ev


# ----------------------------------------------------------------------------- GPD
def fit_gpd(y: np.ndarray) -> tuple[float, float]:
    xi, _, sigma = stats.genpareto.fit(y, floc=0.0)
    return float(xi), float(sigma)


def return_level(u, xi, sigma, lam, T):
    m = lam * np.asarray(T, float)
    if abs(xi) < 1e-9:
        return u + sigma * np.log(m)
    return u + sigma / xi * (m ** xi - 1.0)


def return_period(u, xi, sigma, lam, x):
    """Years between storms whose peak exceeds x (x >= u)."""
    z = np.asarray(x, float) - u
    surv = stats.genpareto.sf(z, xi, loc=0.0, scale=sigma)
    with np.errstate(divide="ignore"):
        return 1.0 / (lam * surv)


def gpd_moment3(xi, sigma):
    """E[Y^3] for Y ~ GPD(xi, sigma); finite for xi < 1/3."""
    assert xi < 1 / 3
    return 6 * sigma ** 3 / ((1 - xi) * (1 - 2 * xi) * (1 - 3 * xi))


def seasonal_rate(weeks: np.ndarray, lam: float, sd_weeks: float) -> np.ndarray:
    counts = np.bincount(weeks, minlength=53)[1:53].astype(float)
    k = np.arange(-26, 26)
    ker = np.exp(-0.5 * (k / sd_weeks) ** 2)
    ker /= ker.sum()
    sm = np.array([sum(ker[j + 26] * counts[(t + j) % 52] for j in k) for t in range(52)])
    return sm / sm.sum() * lam


# ----------------------------------------------------------------------------- main
def main():
    df = farm_wind()
    v = df["v_hub"].to_numpy()
    n_yr = len(YEARS)
    u = float(np.quantile(v, CFG["threshold_quantile"]))
    ev = storms(df, u)
    lam = len(ev) / n_yr
    xi, sigma = fit_gpd(ev["excess"].to_numpy())

    # likelihood-ratio test of xi = 0 (exponential tail, Gumbel domain)
    y = ev["excess"].to_numpy()
    ll_gpd = stats.genpareto.logpdf(y, xi, 0, sigma).sum()
    ll_exp = stats.expon.logpdf(y, 0, y.mean()).sum()
    lr = 2 * (ll_gpd - ll_exp)
    p_lr = float(stats.chi2.sf(lr, 1))

    # threshold stability
    stab = []
    for q in CFG["threshold_sensitivity"]:
        uq = float(np.quantile(v, q))
        eq = storms(df, uq)
        xq, sq = fit_gpd(eq["excess"].to_numpy())
        stab.append({"quantile": q, "u": uq, "storms": len(eq), "lambda_per_yr": len(eq) / n_yr,
                     "xi": xq, "sigma": sq, "sigma_star": sq - xq * uq,   # modified scale, constant if GPD holds
                     "x_10yr": float(return_level(uq, xq, sq, len(eq) / n_yr, 10)),
                     "x_50yr": float(return_level(uq, xq, sq, len(eq) / n_yr, 50))})

    # bootstrap by whole years
    rng = np.random.default_rng(CFG["seed"])
    by_year = {yr: ev[ev["year"] == yr]["excess"].to_numpy() for yr in YEARS}
    Ts = CFG["return_periods_yr"]
    boot = []
    for _ in range(CFG["bootstrap_reps"]):
        pick = rng.choice(YEARS, size=n_yr, replace=True)
        yb = np.concatenate([by_year[p] for p in pick])
        xb, sb = fit_gpd(yb)
        boot.append([xb, sb, len(yb) / n_yr] + list(return_level(u, xb, sb, len(yb) / n_yr, Ts)))
    boot = np.array(boot)
    rl = return_level(u, xi, sigma, lam, Ts)
    ci_lo, ci_hi = np.percentile(boot[:, 3:], [5, 95], axis=0)

    # damage index and seasonality
    EI_fit = gpd_moment3(xi, sigma) / u ** 3
    EI_emp = float(ev["damage_index_KU"].mean())
    lam_t = seasonal_rate(ev["week"].to_numpy(), lam, CFG["season_kernel_weeks"])
    raw_t = np.bincount(ev["week"].to_numpy(), minlength=53)[1:53] / n_yr

    ev.round(4).to_csv(HERE / "storm_events.csv", index=False)
    out = {
        "meta": {"description": "POT/GPD storm model for hub-height (80 m) farm-mean hourly wind, "
                                "Rush Creek I & II, WIND Toolkit 2007-2014; see storm_evt.py",
                 "config": CFG, "hours": int(len(v)), "years": n_yr},
        "u_m_s": u, "xi": xi, "sigma": sigma, "lambda_per_yr": lam, "n_storms": int(len(ev)),
        "lr_test_xi0": {"LR": float(lr), "p_value": p_lr},
        "hub_wind_mean_m_s": float(v.mean()), "hub_wind_max_m_s": float(v.max()),
        "damage_index": {"form": "(v_peak/u - 1)^3, Klawa and Ulbrich (2003)",
                         "E_I_fitted": float(EI_fit), "E_I_empirical": EI_emp},
        "return_levels": [{"T_yr": T, "v_peak_m_s": float(x), "ci90_lo": float(lo), "ci90_hi": float(hi),
                           "damage_index": float(max(x / u - 1, 0) ** 3)}
                          for T, x, lo, hi in zip(Ts, rl, ci_lo, ci_hi)],
        "bootstrap_xi_ci90": [float(np.percentile(boot[:, 0], 5)), float(np.percentile(boot[:, 0], 95))],
        "threshold_stability": stab,
        "storm_rate_by_week": {int(t + 1): float(lam_t[t]) for t in range(52)},
        "storm_rate_by_week_raw": {int(t + 1): float(raw_t[t]) for t in range(52)},
        "empirical_return_period_largest": float(return_period(u, xi, sigma, lam, ev["v_peak"].max())),
    }
    (HERE / "storm_evt.json").write_text(json.dumps(out, indent=2))

    P = print
    P(f"Farm hub-height wind: mean {v.mean():.2f} m/s, max {v.max():.2f} m/s over {len(v):,} h")
    P(f"Threshold u = v98 = {u:.2f} m/s; {len(ev)} storms ({lam:.2f}/yr) after {CFG['run_h']} h runs declustering")
    P(f"GPD: xi = {xi:+.3f} (90% CI {out['bootstrap_xi_ci90'][0]:+.3f} to {out['bootstrap_xi_ci90'][1]:+.3f}), "
      f"sigma = {sigma:.3f} m/s; LR test xi = 0: p = {p_lr:.3f}")
    P(f"Damage index E[(v/u-1)^3]: fitted {EI_fit:.5f}, empirical {EI_emp:.5f}")
    P("\nReturn levels (peak hourly farm-mean hub wind):")
    for r in out["return_levels"]:
        P(f"  {r['T_yr']:>4} yr: {r['v_peak_m_s']:5.2f} m/s  (90% CI {r['ci90_lo']:5.2f}-{r['ci90_hi']:5.2f})"
          f"  damage index {r['damage_index']:.4f}")
    P("\nThreshold stability:")
    P(pd.DataFrame(stab).round(3).to_string(index=False))
    P(f"\nLargest storm in the record: {ev['v_peak'].max():.2f} m/s, "
      f"fitted return period {out['empirical_return_period_largest']:.1f} yr")
    top = ev.sort_values("v_peak", ascending=False).head(8)
    P(top[["year", "week", "v_peak", "hours_above_u", "damage_index_KU"]].round(3).to_string(index=False))
    P("\nStorms by month-ish (4-week blocks):", np.add.reduceat(raw_t * n_yr, np.arange(0, 52, 4)).astype(int))


if __name__ == "__main__":
    main()
