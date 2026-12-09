"""
Prepare weekly weather inputs for the Group 9 wind-farm O&M LP from WIND Toolkit data.

Farm: Rush Creek I & II (Xcel/PSCo), eastern Colorado, 300 x Vestas V110-2.0 MW,
80 m hub height (RC1: 200 turbines, Elbert Co.; RC2: 100 turbines, Lincoln /
Kit Carson / Cheyenne Cos.).

Inputs (../WRDB Data):
  WIND Toolkit/...      76 grid points, hourly 2007-2014, local standard time (UTC-7):
                        wind speed, wind direction, air temperature, air pressure, all at 100 m
  WTK-LED Climate .../  28 grid points, hourly 2007-2014, UTC: "precipitation 0m"
                        (an accumulated total in mm, see deaccumulate_precip)

Outputs (this folder): see README.md. Main LP file: lp_weekly_inputs.csv (+ .json).

Run:  python prepare_weather_inputs.py
"""
from pathlib import Path
import glob, json, math
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WTK_DIR = HERE.parent / "WRDB Data" / "WIND Toolkit" / "fe7767c357475eaa7c01ae40677dd164"
PRC_DIR = HERE.parent / "WRDB Data" / "WTK-LED Climate Precipitation" / "fe3b93735c0c41f234f9d848b13a2e1d"
YEARS = list(range(2007, 2015))
HOURS_PER_YEAR = 8760                      # WIND Toolkit drops Feb 29 in leap years

# ----------------------------------------------------------------------------- config
CFG = {
    # turbine and wind profile
    "hub_height_m": 80.0,                  # Rush Creek V110-2.0 hub height
    "measurement_height_m": 100.0,         # WIND Toolkit channel height
    "shear_exponent_alpha": 0.14,          # power law, low vegetation / open grassland
    "rho_standard": 1.225,                 # kg/m3, density of the Vestas power curve
    "cut_out_m_s": 20.0,                   # Vestas 0051-0155, V110-2.0 IEC IIIA
    "re_cut_in_m_s": 18.0,
    "turbine_min_temp_C": -20.0,           # standard-temperature turbine stops below -20 C
    # farm layout: split the WTK points into the two plants by longitude
    "rc1_max_lon": -103.75,                # west polygon (RC1, 200 turbines)
    "rc2_min_lon": -103.215,               # east polygon (RC2, 100 turbines)
    "turbines": {"RC1": 200, "RC2": 100},  # points between the polygons sit on the gen-tie line: weight 0
    # crew working hours, local standard time; hour h means the record stamped h:30
    "work_hours": list(range(7, 17)),      # 07:00-17:00, 10 h/day, all 7 days
    # general turbine access (inspections, minor repairs)
    "access_wind_m_s": 15.0,               # hub-height wind limit for climbing / up-tower work
    "access_wind_sensitivity_m_s": [10.0, 12.0, 15.0, 18.0, 20.0],
    "heavy_rain_mm_per_h": 7.6,            # AMS "heavy rain" rate; thunderstorm / lightning proxy
    "heavy_precip_day_mm": 10.0,           # ETCCDI R10mm heavy-precipitation day -> whole day lost
    "cold_limit_C": -20.0,                 # no climbing below the turbine's own operating limit
    "icing_temp_C": 0.0,                   # precipitation at or below 0 C -> ice accretion
    "icing_precip_mm_per_h": 0.1,
    "icing_persist_h": 12,                 # ice-throw hazard persists 12 h after the last icing hour...
    "icing_clear_temp_C": 2.0,             # ...unless the air has warmed above +2 C
    # blade inspection (rope access / drone + lightning-protection test)
    "blade_wind_m_s": 12.0,                # rope-access wind limit
    "blade_dry_mm_per_h": 0.1,             # blade must be dry: no measurable precipitation
    "blade_min_temp_C": 0.0,               # no blade work below freezing
    "blade_window_threshold": 0.5,         # week admissible if >= 50% of working hours are suitable
    "blade_window_threshold_sensitivity": [0.4, 0.5, 0.6],
    # Rush Creek reported net generation (EIA data via Wikipedia), for calibration of gross -> net
    "rush_creek_actual_net_cf": 0.389,     # 2019-2021 average
    "rated_kW": 2000.0,
}
R_D, G = 287.05, 9.80665                   # dry-air gas constant J/(kg K), gravity m/s2


# ----------------------------------------------------------------------------- helpers
def read_header(path):
    h = open(path).readline().strip().split(",")
    meta = dict(zip(h[0::2], h[1::2]))
    return int(meta["SiteID"]), float(meta["Longitude"]), float(meta["Latitude"]), int(meta["Data Timezone"])

def site_files(folder):
    out = {}
    for f in sorted(glob.glob(str(folder / "*.csv"))):
        sid = int(Path(f).name.split("_")[0])
        out.setdefault(sid, []).append(f)
    return out

def haversine_km(lon1, lat1, lon2, lat2):
    lon1, lat1, lon2, lat2 = map(np.radians, (lon1, lat1, lon2, lat2))
    a = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return 6371.0 * 2 * np.arcsin(np.sqrt(a))

def deaccumulate_precip(c, reset_tol=3.0, persist=3):
    """Turn one year of the accumulated precipitation channel (mm) into hourly amounts.

    The WTK-LED channel is a running total that (a) dips by small amounts from hour to hour,
    (b) has single-hour dropouts (e.g. to 0 then straight back), and (c) is occasionally
    re-based downward when model segments are stitched. A plain diff() would add the noise
    and the dropouts as rain. Instead, count only new highs of the running total; a drop of
    more than reset_tol mm that persists for `persist` hours is treated as a re-base, and the
    running maximum restarts from the new level. Returns (hourly_mm, n_resets).
    """
    inc = np.zeros_like(c)
    m = c[0]
    n_resets = 0
    n = len(c)
    for i in range(1, n):
        x = c[i]
        if x >= m:
            inc[i] = x - m
            m = x
        elif x < m - reset_tol:
            j_end = min(n, i + persist)
            if np.all(c[i:j_end] < m - reset_tol):
                m = x
                n_resets += 1
    return inc, n_resets

def load_power_curve():
    pc = pd.read_csv(HERE / "power_curve_V110-2.0MW.csv")
    v = pc["wind_speed_m_s"].to_numpy(); p = pc["power_kW"].to_numpy().copy()
    # Cut-out is applied separately on the actual wind speed (with hysteresis), so here the
    # plateau is extended past 20 m/s for the density-normalised lookup.
    p[v > 20.0] = CFG["rated_kW"]
    return v, p

def cutout_state(v, cut_out, re_cut_in):
    """1 = turbine allowed to run, 0 = stopped for high wind (hysteresis: stop at >= cut_out,
    restart only once the wind drops below re_cut_in)."""
    s = pd.Series(np.where(v >= cut_out, 0.0, np.where(v < re_cut_in, 1.0, np.nan)))
    return s.ffill().fillna(1.0).to_numpy()


# ----------------------------------------------------------------------------- time index
N = HOURS_PER_YEAR * len(YEARS)
idx = np.arange(N)
year_of = np.array(YEARS)[idx // HOURS_PER_YEAR]
hour_of_year = idx % HOURS_PER_YEAR
day_of_year = hour_of_year // 24                          # 0..364
hour_of_day = hour_of_year % 24
week_of = np.minimum(day_of_year // 7, 51) + 1            # 1..52; Dec 31 folds into week 52
is_work = np.isin(hour_of_day, CFG["work_hours"])


# ----------------------------------------------------------------------------- precipitation
def build_precip():
    files = site_files(PRC_DIR)
    meta, series, qa = [], {}, []
    for sid, fl in files.items():
        assert len(fl) == len(YEARS), (sid, len(fl))
        sid_, lon, lat, tz = read_header(fl[0])
        assert tz == 0, "precipitation expected in UTC"
        hourly_utc = []
        for f in fl:
            c = pd.read_csv(f, skiprows=1)["precipitation 0m"].to_numpy(float)
            assert len(c) == HOURS_PER_YEAR
            inc, nres = deaccumulate_precip(c)
            yr = int(Path(f).stem.split("_")[-1])
            pos = np.clip(np.diff(c), 0, None).sum()
            qa.append({"site": sid, "year": yr, "last_minus_first_mm": c[-1] - c[0],
                       "sum_positive_diffs_mm": pos, "deaccumulated_mm": inc.sum(), "resets": nres})
            hourly_utc.append(inc)
        hourly_utc = np.concatenate(hourly_utc)
        # UTC -> local standard time (UTC-7): local hour i is UTC hour i+7. The last 7 local
        # hours of 2014 have no data and are set to 0 mm.
        local = np.zeros(N)
        local[:-7] = hourly_utc[7:]
        series[sid] = local
        meta.append({"precip_site": sid, "lon": lon, "lat": lat})
    return pd.DataFrame(meta), series, pd.DataFrame(qa)


# ----------------------------------------------------------------------------- main
def main():
    v_pc, p_pc = load_power_curve()
    pmeta, precip, precip_qa = build_precip()

    # WTK sites, groups, weights, nearest precipitation point
    wfiles = site_files(WTK_DIR)
    rows = []
    for sid, fl in wfiles.items():
        assert len(fl) == len(YEARS), (sid, len(fl))
        _, lon, lat, tz = read_header(fl[0])
        assert tz == -7, "WIND Toolkit expected in local standard time (UTC-7)"
        grp = "RC1" if lon <= CFG["rc1_max_lon"] else ("RC2" if lon >= CFG["rc2_min_lon"] else "gen-tie")
        d = haversine_km(lon, lat, pmeta["lon"].to_numpy(), pmeta["lat"].to_numpy())
        k = int(np.argmin(d))
        rows.append({"wtk_site": sid, "lon": lon, "lat": lat, "group": grp,
                     "precip_site": int(pmeta["precip_site"].iloc[k]), "precip_dist_km": round(float(d[k]), 2)})
    sites = pd.DataFrame(rows).sort_values("lon").reset_index(drop=True)
    n_in = sites["group"].value_counts()
    sites["turbines_represented"] = sites["group"].map(
        lambda g: CFG["turbines"][g] / n_in[g] if g in CFG["turbines"] else 0.0)
    sites["weight"] = sites["turbines_represented"] / sum(CFG["turbines"].values())

    # daily precipitation totals (local days) per precipitation point -> heavy-day flag per hour
    heavy_day = {}
    for sid, p in precip.items():
        daily = p.reshape(-1, 24).sum(axis=1)
        heavy_day[sid] = np.repeat(daily >= CFG["heavy_precip_day_mm"], 24)

    thr = CFG["access_wind_sensitivity_m_s"]
    groups = ["farm", "RC1", "RC2"]
    acc = {g: {k: np.zeros(N) for k in
               ["w", "P", "A", "PA", "B", "v", "rho", "T", "prec", "lim_wind", "lim_prec", "lim_ice", "lim_cold"]
               + [f"A_{t:g}" for t in thr]} for g in groups}
    site_cf = []

    shear = (CFG["hub_height_m"] / CFG["measurement_height_m"]) ** CFG["shear_exponent_alpha"]
    dz = CFG["hub_height_m"] - CFG["measurement_height_m"]
    for _, s in sites.iterrows():
        dfs = [pd.read_csv(f, skiprows=1) for f in wfiles[s.wtk_site]]
        df = pd.concat(dfs, ignore_index=True)
        assert len(df) == N and df[["wind speed at 100m (m/s)", "air temperature at 100m (C)",
                                    "air pressure at 100m (Pa)"]].notna().all().all()
        assert (df["Year"].to_numpy() == year_of).all()
        v100 = df["wind speed at 100m (m/s)"].to_numpy(float)
        T = df["air temperature at 100m (C)"].to_numpy(float)
        p100 = df["air pressure at 100m (Pa)"].to_numpy(float)
        TK = T + 273.15
        v = v100 * shear                                   # hub-height wind (power law)
        p_hub = p100 * np.exp(-G * dz / (R_D * TK))        # hydrostatic, 100 m -> 80 m
        rho = p_hub / (R_D * TK)                           # dry air
        v_norm = v * (rho / CFG["rho_standard"]) ** (1 / 3)  # IEC 61400-12-1 density normalisation
        P = np.interp(v_norm, v_pc, p_pc, left=0.0, right=CFG["rated_kW"])
        P *= cutout_state(v, CFG["cut_out_m_s"], CFG["re_cut_in_m_s"])
        P[T < CFG["turbine_min_temp_C"]] = 0.0
        P_MWh = P / 1000.0                                 # MWh per turbine-hour

        pr = precip[s.precip_site]
        hd = heavy_day[s.precip_site]
        ice_event = (T <= CFG["icing_temp_C"]) & (pr >= CFG["icing_precip_mm_per_h"])
        ice = pd.Series(ice_event.astype(float)).rolling(CFG["icing_persist_h"], min_periods=1).max().to_numpy() > 0
        ice &= T <= CFG["icing_clear_temp_C"]
        lim_prec = (pr >= CFG["heavy_rain_mm_per_h"]) | hd
        lim_cold = T < CFG["cold_limit_C"]
        not_weather = ~(lim_prec | ice | lim_cold)          # everything except the wind limit
        A = not_weather & (v <= CFG["access_wind_m_s"])
        B = (not_weather & (v <= CFG["blade_wind_m_s"]) & (pr < CFG["blade_dry_mm_per_h"])
             & (T >= CFG["blade_min_temp_C"]))

        site_cf.append({"wtk_site": s.wtk_site, "group": s.group,
                        "mean_v_hub": v.mean(), "mean_rho": rho.mean(), "gross_cf": P.mean() / CFG["rated_kW"]})
        if s.weight == 0:
            continue
        for g in ("farm", s.group):
            w = s.weight if g == "farm" else 1.0 / n_in[s.group]
            a = acc[g]
            a["w"] += w; a["P"] += w * P_MWh; a["A"] += w * A; a["PA"] += w * P_MWh * A; a["B"] += w * B
            a["v"] += w * v; a["rho"] += w * rho; a["T"] += w * T; a["prec"] += w * pr
            a["lim_wind"] += w * (v > CFG["access_wind_m_s"]); a["lim_prec"] += w * lim_prec
            a["lim_ice"] += w * ice; a["lim_cold"] += w * lim_cold
            for t in thr:
                a[f"A_{t:g}"] += w * (not_weather & (v <= t))

    # ------------------------------------------------------------------ weekly, per year
    def weekly_table(g):
        a = acc[g]
        h = pd.DataFrame({"year": year_of, "week": week_of, "work": is_work,
                          **{k: a[k] / a["w"] for k in a if k != "w"}})
        full = h.groupby(["year", "week"])
        work = h[h.work].groupby(["year", "week"])
        out = pd.DataFrame({
            "a_t": work["A"].mean(),
            "e_full": full["P"].mean(),
            "e_work": work["P"].mean(),
            "e_access": work["PA"].sum() / work["A"].sum(),
            "b_t": work["B"].mean(),
            "cf_gross": full["P"].mean() / (CFG["rated_kW"] / 1000),
            "v_hub_mean": full["v"].mean(),
            "rho_mean": full["rho"].mean(),
            "T_mean_C": full["T"].mean(),
            "precip_mm": full["prec"].sum(),
            "lost_wind": work["lim_wind"].mean(),
            "lost_precip": work["lim_prec"].mean(),
            "lost_icing": work["lim_ice"].mean(),
            "lost_cold": work["lim_cold"].mean(),
            **{f"a_t_v{t:g}": work[f"A_{t:g}"].mean() for t in thr},
        })
        # pooled heavy-precipitation days per week at the farm level (turbine-weighted share of points)
        return out.reset_index()

    wk = {g: weekly_table(g) for g in groups}
    by_year = wk["farm"]

    # ------------------------------------------------------------------ reference-year statistics
    metrics = [c for c in by_year.columns if c not in ("year", "week")]
    stats = by_year.groupby("week")[metrics].agg(["mean", "std", "var", "min", "max",
                                                  lambda x: x.quantile(0.10), lambda x: x.quantile(0.90)])
    stats.columns = [f"{m}_{s}" for m, s in stats.columns]
    stats.columns = [c.replace("<lambda_0>", "p10").replace("<lambda_1>", "p90") for c in stats.columns]
    # e_access is a ratio: the reference value is the pooled ratio over all 8 years
    h = pd.DataFrame({"week": week_of, "work": is_work, "PA": acc["farm"]["PA"] / acc["farm"]["w"],
                      "A": acc["farm"]["A"] / acc["farm"]["w"]})
    hw = h[h.work].groupby("week")
    stats["e_access_mean"] = hw["PA"].sum() / hw["A"].sum()

    long = (stats.reset_index().melt(id_vars="week", var_name="col", value_name="value"))
    long[["metric", "stat"]] = long["col"].str.rsplit("_", n=1, expand=True)
    long = long.pivot_table(index=["metric", "week"], columns="stat", values="value").reset_index()
    long = long[["metric", "week", "mean", "std", "var", "min", "p10", "p90", "max"]]
    long["n_years"] = len(YEARS)

    # ------------------------------------------------------------------ calibration and QA
    annual = by_year.copy()
    hrs = np.where(annual.week == 52, 8 * 24, 7 * 24)
    annual["e_x_h"] = annual.e_full * hrs
    cf_year = annual.groupby("year")["e_x_h"].sum() / (8760 * CFG["rated_kW"] / 1000)
    gross_cf = float(acc["farm"]["P"].mean() / (CFG["rated_kW"] / 1000))
    net_to_gross = CFG["rush_creek_actual_net_cf"] / gross_cf

    # ------------------------------------------------------------------ main LP file
    ref = stats.reset_index()
    cal = pd.Timestamp("2015-01-01")                       # any non-leap year, for date labels
    start = cal + pd.to_timedelta((ref.week - 1) * 7, unit="D")
    end = start + pd.to_timedelta(np.where(ref.week == 52, 7, 6), unit="D")
    lp = pd.DataFrame({
        "week": ref.week,
        "dates": [f"{a:%b %d}-{b:%b %d}" for a, b in zip(start, end)],
        "a_t": ref.a_t_mean, "a_t_sd": ref.a_t_std,
        "e_full": ref.e_full_mean, "e_full_sd": ref.e_full_std,
        "e_work": ref.e_work_mean, "e_work_sd": ref.e_work_std,
        "e_access": ref.e_access_mean, "e_access_sd": ref.e_access_std,
        "e_full_net": ref.e_full_mean * net_to_gross,
        "e_work_net": ref.e_work_mean * net_to_gross,
        "e_access_net": ref.e_access_mean * net_to_gross,
        "b_t": ref.b_t_mean, "b_t_sd": ref.b_t_std,
        "W_blade": (ref.b_t_mean >= CFG["blade_window_threshold"]).astype(int),
    })
    lp_round = lp.round({c: 4 for c in lp.columns if c not in ("week", "dates", "W_blade")})
    lp_round.to_csv(HERE / "lp_weekly_inputs.csv", index=False)

    # sensitivity: access wind limit and blade-window threshold
    sens = pd.DataFrame({"week": ref.week})
    for t in thr:
        sens[f"a_t_wind_{t:g}ms"] = ref[f"a_t_v{t:g}_mean"].round(4)
        sens[f"a_t_wind_{t:g}ms_sd"] = ref[f"a_t_v{t:g}_std"].round(4)
    for q in CFG["blade_window_threshold_sensitivity"]:
        sens[f"W_blade_b{q:g}"] = (ref.b_t_mean >= q).astype(int)
    sens.to_csv(HERE / "sensitivity_access_limits.csv", index=False)

    # diagnostics: what limits access each week, plus physical means; RC1 / RC2 split
    diag_cols = ["cf_gross", "v_hub_mean", "rho_mean", "T_mean_C", "precip_mm",
                 "lost_wind", "lost_precip", "lost_icing", "lost_cold"]
    diag = pd.DataFrame({"week": ref.week})
    for c in diag_cols:
        diag[c] = ref[f"{c}_mean"]
    for g in ("RC1", "RC2"):
        s = wk[g].groupby("week")[["a_t", "e_full", "b_t"]].mean()
        for c in s.columns:
            diag[f"{c}_{g}"] = s[c].to_numpy()
    diag.round(4).to_csv(HERE / "weekly_diagnostics.csv", index=False)

    by_year.round(4).to_csv(HERE / "weekly_by_year.csv", index=False)
    long.round(6).to_csv(HERE / "weekly_stats_long.csv", index=False)
    sites.round(4).to_csv(HERE / "site_weights.csv", index=False)

    # dictionary form for the LP: {parameter: {week: value}}
    def d(col): return {int(w): float(round(x, 4)) for w, x in zip(lp.week, lp[col])}
    js = {
        "meta": {
            "description": "Weekly weather inputs for the Rush Creek (300 x V110-2.0 MW) O&M LP, "
                           "reference year = mean of 2007-2014 WIND Toolkit data",
            "units": {"a_t": "fraction of working hours accessible (turbine-weighted)",
                      "e_*": "MWh per turbine-hour of downtime", "b_t": "fraction of working hours "
                      "suitable for blade inspection", "W_blade": "1 = week admissible for blade inspection"},
            "config": CFG,
            "gross_capacity_factor_2007_2014": round(gross_cf, 4),
            "gross_capacity_factor_by_year": {int(k): round(float(v), 4) for k, v in cf_year.items()},
            "net_to_gross": round(net_to_gross, 4),
            "W_blade_weeks": [int(w) for w in lp.week[lp.W_blade == 1]],
        },
        **{c: d(c) for c in ["a_t", "a_t_sd", "e_full", "e_full_sd", "e_work", "e_work_sd",
                             "e_access", "e_access_sd", "e_full_net", "e_work_net", "e_access_net",
                             "b_t", "b_t_sd"]},
        "W_blade": {int(w): int(x) for w, x in zip(lp.week, lp.W_blade)},
    }
    with open(HERE / "lp_weekly_inputs.json", "w") as f:
        json.dump(js, f, indent=1)

    # ------------------------------------------------------------------ QA report
    pq = precip_qa.groupby("year")[["last_minus_first_mm", "sum_positive_diffs_mm", "deaccumulated_mm", "resets"]].mean()
    sc = pd.DataFrame(site_cf).groupby("group")[["mean_v_hub", "mean_rho", "gross_cf"]].mean()
    lines = []
    P = lambda *x: lines.append(" ".join(str(i) for i in x))
    P("QA REPORT - prepare_weather_inputs.py")
    P("=" * 70)
    P(f"WTK points: {len(sites)} ({ {k: int(v) for k, v in n_in.items()} }); precipitation points: {len(pmeta)}")
    P(f"Hours per point: {N} (8 years x 8760; Feb 29 absent in source). No missing values.")
    P(f"Max distance WTK point -> nearest precipitation point: {sites.precip_dist_km.max():.2f} km")
    P(f"Shear factor 100 m -> {CFG['hub_height_m']:.0f} m: {shear:.4f} (alpha = {CFG['shear_exponent_alpha']})")
    P("\nPer-group means over 2007-2014 (all points, before turbine weighting):")
    P(sc.round(3).to_string())
    P(f"\nFarm gross capacity factor 2007-2014 (turbine-weighted): {gross_cf:.3f}")
    P("By year:", {int(k): round(float(v), 3) for k, v in cf_year.items()})
    P(f"Rush Creek reported net CF 2019-2021: {CFG['rush_creek_actual_net_cf']:.3f} -> net/gross = {net_to_gross:.3f}"
      f" (implied total losses {1-net_to_gross:.1%}; NREL 2024 COE Review reference site: 18.8%)")
    P("\nPrecipitation de-accumulation, mean over 28 points (mm/yr):")
    P(pq.round(1).to_string())
    P(f"Annual mean, de-accumulated: {pq.deaccumulated_mm.mean():.0f} mm/yr")
    hd_days = np.mean([heavy_day[s].reshape(-1, 24)[:, 0].sum() / len(YEARS) for s in heavy_day])
    P(f"Heavy-precipitation days (>= {CFG['heavy_precip_day_mm']:g} mm) per year, mean over points: {hd_days:.1f}")
    P("\nReference-year summary (mean of 52 weekly values):")
    for c in ["a_t", "e_full", "e_work", "e_access", "b_t"]:
        P(f"  {c:9s} mean {lp[c].mean():.3f}  min {lp[c].min():.3f} (wk {int(lp.week[lp[c].idxmin()])})"
          f"  max {lp[c].max():.3f} (wk {int(lp.week[lp[c].idxmax()])})  mean inter-annual sd {lp[c + '_sd'].mean():.3f}")
    P(f"Blade-inspection weeks (b_t >= {CFG['blade_window_threshold']}): {js['meta']['W_blade_weeks']}")
    lw = diag[["lost_wind", "lost_precip", "lost_icing", "lost_cold"]].mean()
    P("Share of working hours failing each access limit (limits overlap):", lw.round(3).to_dict())
    # consistency checks
    e_ann = float((lp.e_full * np.where(lp.week == 52, 8, 7)).sum() / 365)
    P(f"\nCheck: hour-weighted mean of weekly e_full = {e_ann:.4f} vs hourly mean {gross_cf*2:.4f} MWh/turbine-h")
    assert abs(e_ann - gross_cf * 2) < 1e-6
    assert (lp.a_t.between(0, 1)).all() and (lp.b_t.between(0, 1)).all()
    assert (lp.e_access <= 2.0).all() and (lp.e_full <= 2.0).all()
    P("All assertions passed.")
    txt = "\n".join(lines)
    (HERE / "qa_report.txt").write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
