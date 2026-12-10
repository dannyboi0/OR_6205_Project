"""
Baseline solve: reference-year (8-year mean) weather in every week, every other input at its
current value in data/*.csv. Writes results/ and prints the budget and the verification checks.

    python run_baseline.py
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

import om_lp

OUT = om_lp.HERE / "results"


def checks(inp: dict, res: dict) -> list[tuple[str, bool, str]]:
    """Hand checks of the solution (verification section of the report)."""
    s, d, tk, T = inp["s"], inp["d"], inp["tasks"], inp["T"]
    sc, bu, n = res["schedule"], res["budget"], res["n_tech"]
    out = []
    # 1. C1: every task completed on every turbine
    for k in tk.index:
        tot = sc[f"y_{k}"].sum()
        out.append((f"C1 {k}: sum_t y = N_k", abs(tot - tk.loc[k, "N_k"]) < 1e-6, f"{tot:.4f} vs {tk.loc[k, 'N_k']:.0f}"))
    # 2. C2: no blade work outside W_blade
    outside = [t for t in T if t not in inp["W_k"]["blade_lps"]]
    bad = sc.loc[outside, "y_blade_lps"].abs().sum()
    out.append(("C2 blade work outside W_blade = 0", bad < 1e-9, f"{bad:.2e} turbine-tasks in weeks {outside}"))
    # 3. C3: backlog balance, hand-computed week by week, and every failure repaired in the year
    b_prev, worst = 0.0, 0.0
    for t in T:
        worst = max(worst, abs(sc.loc[t, "b_t"] - (b_prev + d["phi"] - sc.loc[t, "r_t"])))
        b_prev = sc.loc[t, "b_t"]
    out.append(("C3 backlog balance holds every week", worst < 1e-6, f"max error {worst:.2e}"))
    out.append(("C3 repairs = expected failures", abs(sc["r_t"].sum() - d["mu_minor"]) < 1e-6,
                f"{sc['r_t'].sum():.3f} vs mu_minor {d['mu_minor']:.3f}"))
    # 4. C4 hand check in the busiest week
    tb = int(sc["work_hours"].idxmax())
    lhs = sum(tk.loc[k, "l_k"] * sc.loc[tb, f"y_{k}"] for k in tk.index) + s["l_m"] * sc.loc[tb, "r_t"]
    rhs = inp["a"][tb] * s["H_eff"] * n + sc.loc[tb, "o_t"]
    out.append((f"C4 by hand, busiest week {tb}", lhs <= rhs + 1e-6, f"{lhs:.1f} <= {rhs:.1f} tech-h"))
    # 5. C5 every week
    worst5 = max(sc.loc[t, "o_t"] - inp["a"][t] * n * s["o_max"] for t in T)
    out.append(("C5 overtime cap holds every week", worst5 <= 1e-6, f"max excess {worst5:.2e} h"))
    # 6. Objective recomputed from the variable values
    Zh = sc[["cost_overtime", "cost_insp_downtime", "cost_repair_downtime", "cost_backlog_downtime"]].sum().sum()
    out.append(("Objective recomputed by hand = solver Z*", abs(Zh - bu["Z_star"]) < 1e-4 * max(1, bu["Z_star"]),
                f"{Zh:,.2f} vs {bu['Z_star']:,.2f}"))
    # 7. Hours bookkeeping: total work = sum_k l_k N_k + l_m mu_minor
    wh = (tk["l_k"] * tk["N_k"]).sum() + s["l_m"] * d["mu_minor"]
    out.append(("Total hours = sum l_k N_k + l_m mu_minor", abs(bu["work_hours"] - wh) < 1e-4, f"{bu['work_hours']:,.1f} vs {wh:,.1f}"))
    # 8. Whole-number crews of at least n_min, and no visit shorter than the stop-climb-restart floor
    crews = [s["crew_m"]] + list(tk["crew_k"])
    out.append(("Crews are whole numbers >= n_min", all(c == int(c) and c >= s["n_min"] for c in crews),
                f"minor repair {s['crew_m']:.0f}, tasks {[int(c) for c in tk['crew_k']]}, n_min {s['n_min']:.0f}"))
    durs = [s["d_m"]] + list(tk["d_k"])
    out.append(("Every visit's downtime >= t_floor", min(durs) >= s["t_floor"] - 1e-12,
                f"shortest {min(durs):.2f} h vs t_floor {s['t_floor']:.2f} h"))
    lab = abs(s["l_m"] - s["crew_m"] * s["d_m"]) + (tk["l_k"] - tk["crew_k"] * tk["d_k"]).abs().sum()
    out.append(("Labour = crew x time at turbine", lab < 1e-9, f"l_m {s['l_m']:.2f}, l_k {list(tk['l_k'].round(2))} tech-h"))
    # 9. Second solver gives the same optimum
    alt = om_lp.solve(inp, solver="PULP_CBC_CMD")
    same = alt["status"] == "Optimal" and abs(alt["budget"]["Z_star"] - bu["Z_star"]) < 1e-3 * max(1, bu["Z_star"])
    out.append((f"Same Z* with {alt['solver']}", same,
                f"{alt.get('budget', {}).get('Z_star', float('nan')):,.2f} vs {bu['Z_star']:,.2f} ({res['solver']})"))
    return out


def main() -> None:
    OUT.mkdir(exist_ok=True)
    inp = om_lp.load_inputs()
    res = om_lp.solve(inp)
    assert res["status"] == "Optimal", res["status"]
    s, d, bu, sc = inp["s"], inp["d"], res["budget"], res["schedule"]

    sc.round(6).to_csv(OUT / "baseline_schedule.csv")
    lines = [
        ("Technician payroll", "n_tech W", bu["payroll"], "C0", "cash"),
        ("Overtime pay", "sum w_o o_t", bu["overtime_cost"], "Z*", "cash"),
        ("Materials and small parts", "proxy for sum c_k N_k + c_m mu_minor", bu["materials"], "C0", "cash"),
        ("Expected major component replacements", "EC_MCR", bu["EC_MCR"], "C0", "cash"),
        ("Lost revenue: inspection downtime", "pi sum e_dn d_k y", bu["insp_downtime_cost"], "Z*", "lost revenue"),
        ("Lost revenue: minor-repair downtime", "pi sum e_dn d_m r", bu["repair_downtime_cost"], "Z*", "lost revenue"),
        ("Lost revenue: backlog downtime", "pi sum e_bk tau b", bu["backlog_downtime_cost"], "Z*", "lost revenue"),
    ]
    pd.DataFrame(lines, columns=["item", "symbol", "usd_per_yr", "part", "kind"]).to_csv(OUT / "baseline_budget.csv", index=False)

    tk = inp["tasks"]
    per_visit = {"t_floor_h": s["t_floor"],
                 "minor_repair": {"crew": s["crew_m"], "t_onsite_h": s["t_m_eff"], "tech_h": s["l_m"], "downtime_h": s["d_m"]},
                 **{k: {"crew": float(tk.loc[k, "crew_k"]), "t_onsite_h": float(tk.loc[k, "t_k_eff"]),
                        "tech_h": float(tk.loc[k, "l_k"]), "downtime_h": float(tk.loc[k, "d_k"])} for k in tk.index}}
    summary = {"status": res["status"], "solver": res["solver"], "inputs_derived": d, "per_visit": per_visit,
               "budget": bu, "blade_weeks": inp["W_k"]["blade_lps"],
               "weeks_with_inspections": [int(t) for t in inp["T"] if sc.loc[t, "inspections"] > 1e-6]}
    (OUT / "baseline_summary.json").write_text(json.dumps(summary, indent=2))

    ck = checks(inp, res)
    with open(OUT / "baseline_report.txt", "w", encoding="utf-8") as f:
        def p(x=""):
            print(x)
            f.write(x + "\n")
        p("BASELINE - Rush Creek 300 x V110-2.0 MW, operating year 4, reference-year weather")
        p("=" * 78)
        p(f"Solver {res['solver']}: {res['status']}   n_tech = {bu['n_tech']:.0f}   P = {d['P_MW']:.0f} MW")
        p(f"mu_minor = {d['mu_minor']:.1f}/yr (phi = {d['phi']:.2f}/wk)   mu_MCR = {d['mu_MCR']:.2f}/yr")
        tk = inp["tasks"]
        p(f"Visit floor t_floor = {s['t_floor']:.2f} h (stop, lock out, climb, descend, restart)")
        p(f"Minor repair: {s['crew_m']:.0f} techs x {s['t_m_eff']:.2f} h = {s['l_m']:.2f} tech-h, downtime {s['d_m']:.2f} h")
        for k in tk.index:
            p(f"Task {k}: {tk.loc[k, 'crew_k']:.0f} techs x {tk.loc[k, 't_k_eff']:.2f} h = {tk.loc[k, 'l_k']:.2f} tech-h,"
              f" downtime {tk.loc[k, 'd_k']:.2f} h")
        p(f"Workload {bu['work_hours']:,.0f} tech-h (inspections {bu['insp_hours']:,.0f}, minor repairs {bu['repair_hours']:,.0f})"
          f" vs accessible regular capacity {bu['regular_capacity_hours']:,.0f} -> {bu['work_hours'] / bu['regular_capacity_hours']:.1%}")
        p()
        for item, sym, usd, part, kind in lines:
            p(f"  {item:<42s} {usd:>14,.0f}   [{part}, {kind}]")
        p(f"  {'Z* (LP objective)':<42s} {bu['Z_star']:>14,.0f}")
        p(f"  {'C0 (constant)':<42s} {bu['C0']:>14,.0f}")
        p(f"  {'Total OpEx = Z* + C0':<42s} {bu['OpEx']:>14,.0f}")
        p(f"  {'Cash budget (excl. lost revenue)':<42s} {bu['cash_budget']:>14,.0f}")
        p(f"  {'EC_MCR high case':<42s} {bu['EC_MCR_high']:>14,.0f}")
        p(f"  {'Benchmark B (ATB $43/kW-yr)':<42s} {bu['B']:>14,.0f}")
        p(f"  {'Benchmark: Rush Creek year-4 forecast':<42s} {bu['RC_year4_benchmark']:>14,.0f}   (production O&M, excl. MCRs)")
        p(f"  {'Benchmark: Rush Creek MCR capital / yr':<42s} {d['mcr_capital_per_yr']:>14,.0f}")
        p()
        p(f"Lost energy {bu['lost_energy_MWh']:,.0f} MWh; overtime {bu['overtime_hours']:,.0f} h; backlog {bu['backlog_turbine_weeks']:.2f} turbine-weeks")
        p(f"Weeks with inspections: {summary['weeks_with_inspections']}")
        p(f"C4 binding in weeks: {bu['binding_C4_weeks']}")
        p(f"V(n) = {bu['V_n']:,.0f} $/yr vs W = {s['W']:,.0f}")
        p()
        p("Verification")
        for name, ok, info in ck:
            p(f"  [{'PASS' if ok else 'FAIL'}] {name}: {info}")
        assert all(ok for _, ok, _ in ck), "a verification check failed"
        p("All checks passed.")


if __name__ == "__main__":
    main()
