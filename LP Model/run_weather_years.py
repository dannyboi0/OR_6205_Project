"""
Weather sensitivity: solve the baseline LP once per historical weather year (2007-2014) instead of
the reference-year mean. Each year is solved with that year's weather known in advance, so its Z*
is a hindsight cost; the reference-year baseline is the planning figure.

    python run_weather_years.py
"""
from __future__ import annotations

import pandas as pd

import om_lp

OUT = om_lp.HERE / "results"


def main() -> pd.DataFrame:
    OUT.mkdir(exist_ok=True)
    rows = []
    for label, weekly in [("reference", None)] + [(str(y), om_lp.weekly_for_year(y)) for y in range(2007, 2015)]:
        inp = om_lp.load_inputs(weekly=weekly)
        res = om_lp.solve(inp)
        bu = res["budget"]
        rows.append({"weather": label, "status": res["status"], "blade_weeks": len(inp["W_k"]["blade_lps"]),
                     "mean_a_t": sum(inp["a"].values()) / 52, "Z_star": bu["Z_star"],
                     "insp_downtime_cost": bu["insp_downtime_cost"], "repair_downtime_cost": bu["repair_downtime_cost"],
                     "overtime_h": bu["overtime_hours"], "OpEx": bu["OpEx"], "V_n": bu["V_n"]})
    df = pd.DataFrame(rows).set_index("weather")
    df.round(4).to_csv(OUT / "weather_years.csv")
    print(df.to_string(float_format=lambda x: f"{x:,.3f}"))
    return df


if __name__ == "__main__":
    main()
