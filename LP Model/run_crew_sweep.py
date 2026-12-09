"""
Crew-size sweep (task brief, steps 2-4): solve the LP once per n_tech and record Z*(n), overtime,
backlog, the value of one more technician V(n) from the C4/C5 shadow prices, and the actual change
Z*(n) - Z*(n+1) as a check on V(n).

    python run_crew_sweep.py [n_max]      (default n_max = 30)
"""
from __future__ import annotations

import sys

import pandas as pd

import om_lp

OUT = om_lp.HERE / "results"


def main(n_max: int = 30) -> pd.DataFrame:
    OUT.mkdir(exist_ok=True)
    inp = om_lp.load_inputs()
    s = inp["s"]
    n_lo = int(s["n_min"])
    rows = []
    for n in range(1, n_max + 1):
        res = om_lp.solve(inp, n_tech=n)
        row = {"n_tech": n, "status": res["status"], "below_n_min": n < n_lo}
        if res["status"] == "Optimal":
            bu = res["budget"]
            row.update({
                "Z_star": bu["Z_star"], "overtime_h": bu["overtime_hours"], "overtime_cost": bu["overtime_cost"],
                "insp_downtime_cost": bu["insp_downtime_cost"], "repair_downtime_cost": bu["repair_downtime_cost"],
                "backlog_downtime_cost": bu["backlog_downtime_cost"],
                "downtime_cost": bu["insp_downtime_cost"] + bu["repair_downtime_cost"] + bu["backlog_downtime_cost"],
                "backlog_turbine_weeks": bu["backlog_turbine_weeks"], "payroll": bu["payroll"],
                "Z_plus_payroll": bu["Z_star"] + bu["payroll"], "C0": bu["C0"], "OpEx": bu["OpEx"],
                "cash_budget": bu["cash_budget"],
                "utilisation": bu["work_hours"] / (bu["regular_capacity_hours"] + bu["overtime_hours"]),
                "V_n": bu["V_n"], "binding_C4_weeks": len(bu["binding_C4_weeks"]),
            })
        rows.append(row)
    df = pd.DataFrame(rows).set_index("n_tech")
    df["Z_drop_next"] = df["Z_star"] - df["Z_star"].shift(-1)      # actual saving from technician n+1
    feas = df[df["status"] == "Optimal"]
    n_cost = int(feas["Z_plus_payroll"].idxmin())
    # decision rule: V(n-1) > W and V(n) < W
    rule = [n for n in feas.index if n - 1 in feas.index and feas.loc[n - 1, "V_n"] > s["W"] and feas.loc[n, "V_n"] < s["W"]]
    df.round(4).to_csv(OUT / "crew_sweep.csv")
    pd.set_option("display.width", 200)
    cols = ["status", "Z_star", "overtime_h", "backlog_turbine_weeks", "Z_plus_payroll", "utilisation", "V_n", "Z_drop_next"]
    print(df[cols].to_string(float_format=lambda x: f"{x:,.1f}"))
    print(f"\nSmallest feasible crew: {int(feas.index.min())}")
    print(f"Lowest Z* + W n at n = {n_cost} (${feas.loc[n_cost, 'Z_plus_payroll']:,.0f}); OpEx there ${feas.loc[n_cost, 'OpEx']:,.0f}")
    print(f"V(n) rule (V(n-1) > W = {s['W']:,.0f} > V(n)) satisfied at n = {rule}")
    return df


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 30)
