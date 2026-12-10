"""
Rush Creek I & II (300 x Vestas V110-2.0 MW) operating-year-4 O&M LP.

Formulation: Group 9, Project Part 1 Progress Report, rescaled to 300 turbines.
One change from Part 1: lost energy uses two weekly profiles, as recommended in
Weather Inputs/README.md:
    e_dn[t]  (e_access_net) for on-site downtime of inspections (d_k) and minor repairs (d_m)
    e_bk[t]  (e_full_net)   for backlog downtime (tau = 168 h per failed turbine-week)

Labour and downtime per intervention are built from a whole-number crew and a minimum time per
visit (crews_and_times): l = crew * max(t, t_floor), d = max(t, t_floor).

All numbers come from data/scalars.csv, data/tasks.csv and the weekly weather file.
Nothing numeric is set in this module except the week count.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd
import pulp

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
WEATHER_FILE = HERE.parent / "Weather Inputs" / "lp_weekly_inputs.csv"

# Which weekly columns feed which parameter (see Weather Inputs/README.md, "How to use it in the LP")
E_DOWNTIME_COL = "e_access_net"   # MWh per turbine-h, on-site downtime (d_k, d_m)
E_BACKLOG_COL = "e_full_net"      # MWh per turbine-h, backlog downtime (tau)
ACCESS_COL = "a_t"                # fraction of working hours accessible (C4, C5)
BLADE_COL = "W_blade"             # 1 = week admissible for the blade task (C2)

N_WEEKS = 52


# ----------------------------------------------------------------------------------------------
# Inputs
# ----------------------------------------------------------------------------------------------
def load_scalars(path: Path = DATA / "scalars.csv") -> dict[str, float]:
    df = pd.read_csv(path)
    return dict(zip(df["symbol"], df["value"].astype(float)))


def load_tasks(path: Path = DATA / "tasks.csv") -> pd.DataFrame:
    return pd.read_csv(path).set_index("k")


def load_weekly(path: Path = WEATHER_FILE) -> pd.DataFrame:
    wk = pd.read_csv(path, index_col="week")
    assert list(wk.index) == list(range(1, N_WEEKS + 1)), "weather file must have weeks 1..52"
    return wk


def weekly_for_year(year: int, blade_threshold: float = 0.5) -> pd.DataFrame:
    """One historical weather year (2007-2014) in the same layout as lp_weekly_inputs.csv.
    weekly_by_year.csv holds gross values only, so the net columns use the calibrated
    net/gross ratio from lp_weekly_inputs.json and W_blade is rebuilt from b_t."""
    import json
    folder = WEATHER_FILE.parent
    ratio = json.loads((folder / "lp_weekly_inputs.json").read_text())["meta"]["net_to_gross"]
    by = pd.read_csv(folder / "weekly_by_year.csv")
    wk = by[by["year"] == year].set_index("week").copy()
    assert len(wk) == N_WEEKS, f"no data for {year}"
    for c in ["e_full", "e_work", "e_access"]:
        wk[f"{c}_net"] = wk[c] * ratio
    wk["W_blade"] = (wk["b_t"] >= blade_threshold).astype(int)
    return wk


VISIT_OVERHEAD = ["t_stop", "t_loto", "t_climb", "t_descend", "t_restart"]   # scalars.csv, h per visit


def crews_and_times(s: dict[str, float], tk: pd.DataFrame) -> tuple[dict[str, float], pd.DataFrame]:
    """Labour (l) and downtime (d) of each intervention from a whole-number crew and a time floor.

    A visit keeps the turbine stopped for t_eff = max(t, t_floor) hours, where t is the time the crew
    spends at the turbine (arrival to departure) and t_floor is the time to stop, lock out, climb,
    descend and restart, which every visit needs however small the job. The crew of c technicians is
    there the whole time, so the visit costs l = c * t_eff technician-hours and d = t_eff turbine-hours.
    c must be a whole number and at least n_min (the two-person climbing rule).
    """
    s, tk = dict(s), tk.copy()
    s["t_floor"] = sum(s[x] for x in VISIT_OVERHEAD)
    crews = {"minor repair": s["crew_m"], **{f"task {k}": c for k, c in tk["crew_k"].items()}}
    for name, c in crews.items():
        if c != int(c) or c < s["n_min"]:
            raise ValueError(f"crew for {name} is {c}: it must be a whole number of at least n_min = {s['n_min']:.0f}")
    s["t_m_eff"] = max(s["t_m"], s["t_floor"])
    s["l_m"] = s["crew_m"] * s["t_m_eff"]
    s["d_m"] = s["t_m_eff"]
    tk["t_k_eff"] = tk["t_k"].clip(lower=s["t_floor"])
    tk["l_k"] = tk["crew_k"] * tk["t_k_eff"]
    tk["d_k"] = tk["t_k_eff"]
    return s, tk


def derived(s: dict[str, float]) -> dict[str, float]:
    """Quantities computed from the scalars (Part 1 report, rescaled)."""
    P = s["n_turbines"] * s["P_rated_MW"]                      # MW
    lam_up = s["lam_MCR"] - s["lam_crane"]                     # up-tower MCR rate
    mu_minor = (s["lam_total"] - s["lam_MCR"]) * P             # minor failures per year
    mu_mcr = s["lam_MCR"] * P
    ec_mcr = P * (s["lam_crane"] * s["c_crane"] + lam_up * s["c_uptower"])
    ec_mcr_high = P * s["onoff_ratio"] * (s["lam_crane"] * s["c_crane_high"] + lam_up * s["c_uptower"])
    return {
        "P_MW": P,
        "lam_up": lam_up,
        "mu_minor": mu_minor,
        "phi": mu_minor / N_WEEKS,
        "mu_MCR": mu_mcr,
        "mu_MCR_high": mu_mcr * s["onoff_ratio"],
        "EC_MCR": ec_mcr,
        "EC_MCR_high": ec_mcr_high,
        "materials_per_yr": s["materials_life"] / s["project_life_yr"],
        "mcr_capital_per_yr": s["mcr_capital_life"] / s["project_life_yr"],
        "B": s["B_ATB"] * P * 1000.0,
        "RC_year4_benchmark": s["rc1_MW"] * s["rc1_y4"] + s["rc2_MW"] * s["rc2_y4"],
    }


def load_inputs(weather_file: Path = WEATHER_FILE, weekly: pd.DataFrame | None = None,
                scalars: dict | None = None, tasks: pd.DataFrame | None = None,
                phi_t: dict | None = None, boundary: str = "zero") -> dict:
    """phi_t: minor failures arriving in each week {t: count}; None = the constant mu_minor/52.
    boundary: "zero" (b_0 = 0 and C3_end b_52 = 0, the Part 1 model) or "cyclic" (b_0 = b_52: a
    steady-state year whose year-end backlog wraps into week 1; used with bursty arrivals so a storm
    in week 52 is not forced to be cleared inside week 52)."""
    s = load_scalars() if scalars is None else dict(scalars)
    tk = load_tasks() if tasks is None else tasks.copy()
    wk = load_weekly(weather_file) if weekly is None else weekly.copy()
    s, tk = crews_and_times(s, tk)
    T = list(range(1, N_WEEKS + 1))
    blade_weeks = [t for t in T if int(wk.loc[t, BLADE_COL]) == 1]
    windows = {k: (T if tk.loc[k, "window"] == "all" else blade_weeks) for k in tk.index}
    d = derived(s)
    assert boundary in ("zero", "cyclic")
    return {
        "s": s, "d": d, "tasks": tk, "weekly": wk, "T": T,
        "a": wk[ACCESS_COL].to_dict(),
        "e_dn": wk[E_DOWNTIME_COL].to_dict(),
        "e_bk": wk[E_BACKLOG_COL].to_dict(),
        "W_k": windows,
        "phi_t": {t: d["phi"] for t in T} if phi_t is None else {t: float(phi_t[t]) for t in T},
        "boundary": boundary,
    }


# ----------------------------------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------------------------------
def build_model(inp: dict, n_tech: float | None = None) -> tuple[pulp.LpProblem, dict]:
    s, d, tk, T = inp["s"], inp["d"], inp["tasks"], inp["T"]
    a, e_dn, e_bk = inp["a"], inp["e_dn"], inp["e_bk"]
    n = s["n_tech"] if n_tech is None else n_tech
    K = list(tk.index)
    phi = inp.get("phi_t") or {t: d["phi"] for t in T}
    cyclic = inp.get("boundary", "zero") == "cyclic"

    m = pulp.LpProblem("RushCreek_OM_year4", pulp.LpMinimize)
    y = {(k, t): pulp.LpVariable(f"y_{k}_{t}", lowBound=0) for k in K for t in T}  # turbine-tasks
    r = {t: pulp.LpVariable(f"r_{t}", lowBound=0) for t in T}                       # minor repairs
    b = {t: pulp.LpVariable(f"b_{t}", lowBound=0) for t in T}                       # backlog (turbines)
    o = {t: pulp.LpVariable(f"o_{t}", lowBound=0) for t in T}                       # overtime (tech-h)

    # Objective: overtime pay + value of energy lost to inspection, repair and backlog downtime
    m += pulp.lpSum(
        s["w_o"] * o[t]
        + s["pi"] * (e_dn[t] * (pulp.lpSum(tk.loc[k, "d_k"] * y[k, t] for k in K) + s["d_m"] * r[t])
                     + e_bk[t] * s["tau"] * b[t])
        for t in T
    )

    # C1: every mandatory task done on every turbine that needs it
    for k in K:
        m += pulp.lpSum(y[k, t] for t in T) == tk.loc[k, "N_k"], f"C1_{k}"
    # C2: weather-sensitive tasks only in admissible weeks
    for k in K:
        for t in T:
            if t not in inp["W_k"][k]:
                m += y[k, t] == 0, f"C2_{k}_{t}"
    # C3: backlog balance, b_0 = 0 and b_52 = 0 (or b_0 = b_52 when cyclic)
    for t in T:
        prev = b[t - 1] if t > 1 else (b[T[-1]] if cyclic else 0)
        m += b[t] - prev + r[t] == phi[t], f"C3_{t}"
    if not cyclic:
        m += b[T[-1]] == 0, "C3_end"
    # C4: inspection + repair hours <= accessible regular hours + overtime
    for t in T:
        m += (pulp.lpSum(tk.loc[k, "l_k"] * y[k, t] for k in K) + s["l_m"] * r[t] - o[t]
              <= a[t] * s["H_eff"] * n), f"C4_{t}"
    # C5: overtime cap
    for t in T:
        m += o[t] <= a[t] * n * s["o_max"], f"C5_{t}"
    # C6: non-negativity is in the variable bounds

    return m, {"y": y, "r": r, "b": b, "o": o, "K": K, "n_tech": n}


def get_solver(name: str = "HiGHS"):
    """HiGHS (pip install highspy) by default; falls back to PuLP's bundled CBC."""
    for cand in [name, "HiGHS", "PULP_CBC_CMD"]:
        try:
            sv = pulp.getSolver(cand, msg=False)
            if sv.available():
                return sv
        except Exception:
            continue
    raise RuntimeError("No LP solver available: pip install highspy, or use a PuLP version that bundles CBC")


def solve(inp: dict, n_tech: float | None = None, solver: str = "HiGHS") -> dict:
    m, v = build_model(inp, n_tech)
    sv = get_solver(solver)
    m.solve(sv)
    status = pulp.LpStatus[m.status]
    out = {"model": m, "vars": v, "status": status, "solver": sv.name, "n_tech": v["n_tech"]}
    if status == "Optimal":
        out.update(extract(inp, m, v))
    return out


# ----------------------------------------------------------------------------------------------
# Results
# ----------------------------------------------------------------------------------------------
def extract(inp: dict, m: pulp.LpProblem, v: dict) -> dict:
    s, d, tk, T = inp["s"], inp["d"], inp["tasks"], inp["T"]
    a, e_dn, e_bk = inp["a"], inp["e_dn"], inp["e_bk"]
    K, n = v["K"], v["n_tech"]
    val = lambda x: float(x.value() or 0.0)
    rows = []
    for t in T:
        row = {"week": t, "a_t": a[t], "e_downtime": e_dn[t], "e_backlog": e_bk[t]}
        for k in K:
            row[f"y_{k}"] = val(v["y"][k, t])
        row["inspections"] = sum(row[f"y_{k}"] for k in K)
        row["r_t"] = val(v["r"][t])
        row["b_t"] = val(v["b"][t])
        row["o_t"] = val(v["o"][t])
        row["insp_hours"] = sum(tk.loc[k, "l_k"] * row[f"y_{k}"] for k in K)
        row["repair_hours"] = s["l_m"] * row["r_t"]
        row["work_hours"] = row["insp_hours"] + row["repair_hours"]
        row["regular_capacity"] = a[t] * s["H_eff"] * n
        row["utilisation"] = row["work_hours"] / (row["regular_capacity"] + row["o_t"]) if row["regular_capacity"] else 0
        c4, c5, c3 = m.constraints[f"C4_{t}"], m.constraints[f"C5_{t}"], m.constraints[f"C3_{t}"]
        row["C4_slack"] = -c4.value()          # constraint stored as lhs - rhs <= 0
        row["C4_dual"] = c4.pi                 # <= 0 in a min problem: $ saved per extra tech-h
        row["C5_dual"] = c5.pi
        row["C3_dual"] = c3.pi                 # $ per extra expected failure arriving in week t
        row["cost_overtime"] = s["w_o"] * row["o_t"]
        row["cost_insp_downtime"] = s["pi"] * e_dn[t] * sum(tk.loc[k, "d_k"] * row[f"y_{k}"] for k in K)
        row["cost_repair_downtime"] = s["pi"] * e_dn[t] * s["d_m"] * row["r_t"]
        row["cost_backlog_downtime"] = s["pi"] * e_bk[t] * s["tau"] * row["b_t"]
        rows.append(row)
    sched = pd.DataFrame(rows).set_index("week")

    Z = float(pulp.value(m.objective))
    V = float(sum(s["H_eff"] * a[t] * abs(sched.loc[t, "C4_dual"])
                  + s["o_max"] * a[t] * abs(sched.loc[t, "C5_dual"]) for t in T))
    lost_mwh = float(sum(e_dn[t] * (sum(tk.loc[k, "d_k"] * sched.loc[t, f"y_{k}"] for k in K)
                                    + s["d_m"] * sched.loc[t, "r_t"]) + e_bk[t] * s["tau"] * sched.loc[t, "b_t"]
                         for t in T))
    payroll = n * s["W"]
    C0 = payroll + d["materials_per_yr"] + d["EC_MCR"]
    budget = {
        "n_tech": n,
        "Z_star": Z,
        "overtime_hours": float(sched["o_t"].sum()),
        "overtime_cost": float(sched["cost_overtime"].sum()),
        "insp_downtime_cost": float(sched["cost_insp_downtime"].sum()),
        "repair_downtime_cost": float(sched["cost_repair_downtime"].sum()),
        "backlog_downtime_cost": float(sched["cost_backlog_downtime"].sum()),
        "lost_energy_MWh": lost_mwh,
        "payroll": payroll,
        "materials": d["materials_per_yr"],
        "EC_MCR": d["EC_MCR"],
        "EC_MCR_high": d["EC_MCR_high"],
        "C0": C0,
        "OpEx": Z + C0,
        "cash_budget": payroll + float(sched["cost_overtime"].sum()) + d["materials_per_yr"] + d["EC_MCR"],
        "B": d["B"],
        "RC_year4_benchmark": d["RC_year4_benchmark"],
        "work_hours": float(sched["work_hours"].sum()),
        "insp_hours": float(sched["insp_hours"].sum()),
        "repair_hours": float(sched["repair_hours"].sum()),
        "regular_capacity_hours": float(sched["regular_capacity"].sum()),
        "backlog_turbine_weeks": float(sched["b_t"].sum()),
        "V_n": V,
        "binding_C4_weeks": [int(t) for t in T if sched.loc[t, "C4_slack"] < 1e-6],
        "binding_C5_weeks": [int(t) for t in T if sched.loc[t, "o_t"] > a[t] * n * s["o_max"] - 1e-6 and n > 0],
    }
    return {"schedule": sched, "budget": budget}
