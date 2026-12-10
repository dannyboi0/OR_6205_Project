"""
Figures for the storm sensitivity (run storm_evt.py and run_storm_sensitivity.py first).

    python plot_storm_sensitivity.py

Writes to results/:
    storm_return_levels.png         EVT fit: peak hub wind vs return period, with the 8-year record
    storm_week_vs_crew.png          failures in the T-year storm's week vs what the smallest feasible crew / 25 technicians can repair
    storm_shadow_price_vs_n.png     E[V(n)] against crew size, one line per storm share
    storm_shadow_price_vs_share.png E[V(n)] against storm share for n = 10, 15, 20, 25
"""
from __future__ import annotations

import json
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter

import om_lp
import run_storm_sensitivity as R

OUT = om_lp.HERE / "results"
WI = om_lp.HERE.parent / "Weather Inputs"

TEXT, TEXT2, GRID, SURF = "#191919", "#666666", "#e6e6e6", "#ffffff"
BLUE = ["#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd", "#1757ac", "#0e3d7e"]  # ordinal ramp
GRAY = "#8c8c8c"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": "#bdbdbd", "axes.labelcolor": TEXT,
    "xtick.color": TEXT2, "ytick.color": TEXT2, "axes.titlesize": 12, "axes.titleweight": "bold",
    "axes.titlecolor": TEXT, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURF, "savefig.dpi": 200,
})
money = FuncFormatter(lambda x, _: f"${x/1000:,.0f}k" if x >= 1000 else f"${x:,.0f}")


def note(fig, text):
    fig.text(0.01, 0.01, textwrap.fill(text, 128), ha="left", va="bottom", fontsize=8, color=TEXT2)


def dodge(ys, min_gap):
    """Spread end-label positions (already in plotting units, e.g. log10) at least min_gap apart."""
    order = np.argsort(ys)
    out = np.array(ys, float)
    for a, b in zip(order[:-1], order[1:]):
        if out[b] - out[a] < min_gap:
            out[b] = out[a] + min_gap
    return out


def fig_return_levels(st):
    ev = pd.read_csv(WI / "storm_events.csv")
    n_yr = st["meta"]["years"]
    T = np.logspace(np.log10(1 / st["lambda_per_yr"]) + 0.05, np.log10(200), 200)
    x = R.om_lp_return_level(st, T)
    rl = pd.DataFrame(st["return_levels"])
    v = np.sort(ev["v_peak"].to_numpy())[::-1]
    T_emp = (n_yr + 0.12) / (np.arange(1, len(v) + 1) - 0.44)            # Gringorten positions
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.fill_between(rl["T_yr"], rl["ci90_lo"], rl["ci90_hi"], color="#cce3fd", lw=0, label="90% interval (bootstrap by year)")
    ax.plot(T, x, color=BLUE[4], lw=2, label="GPD fit")
    ax.scatter(T_emp, v, s=14, color=GRAY, zorder=3, label=f"{len(v)} storms, 2007-2014")
    ax.axhline(st["u_m_s"], color=TEXT2, lw=1, ls=":")
    ax.text(0.06, st["u_m_s"] + 0.15, f"threshold u = v98 = {st['u_m_s']:.1f} m/s", color=TEXT2, fontsize=8)
    ax.axvline(n_yr, color=TEXT2, lw=1, ls=":")
    ax.text(n_yr * 0.92, 30.2, "length of record (8 yr)", color=TEXT2, fontsize=8, ha="right")
    for _, r in rl[rl["T_yr"].isin([1, 10, 100])].iterrows():
        ax.annotate(f"{r['T_yr']:.0f}-yr storm: {r['v_peak_m_s']:.1f} m/s", (r["T_yr"], r["v_peak_m_s"]),
                    textcoords="offset points", xytext=(6, -14), ha="left", fontsize=8, color=TEXT)
    ax.set_xscale("log")
    ax.set_xlim(0.05, 200)
    ax.set_xticks([0.1, 1, 2, 5, 10, 25, 50, 100])
    ax.set_xticklabels(["0.1", "1", "2", "5", "10", "25", "50", "100"])
    ax.set_xlabel("Return period (years)")
    ax.set_ylabel("Storm peak, farm-mean hourly hub wind (m/s)")
    ax.set_title("Storm peaks at Rush Creek vs return period (peaks over threshold)", loc="left")
    ax.legend(frameon=False, loc="upper left", fontsize=8)
    note(fig, f"WIND Toolkit 2007-2014, 80 m hub, turbine-weighted. GPD xi = {st['xi']:+.2f}, sigma = {st['sigma']:.2f} m/s, "
              f"{st['lambda_per_yr']:.1f} storms/yr, 48 h declustering. Beyond ~8 yr the curve is extrapolation.")
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(OUT / "storm_return_levels.png")
    plt.close(fig)


def fig_storm_week(st, inp, shares, n_small):
    s, d = inp["s"], inp["d"]
    a = np.array([inp["a"][t] for t in inp["T"]])
    a_storm = float((st["lam_t"] * a).sum() / st["lam_t"].sum())          # access in an average storm week
    cap = lambda n: a_storm * (s["H_eff"] + s["o_max"]) * n / s["l_m"]
    T = np.logspace(0, 2, 60)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    show = [sh for sh in shares if sh > 0]
    for i, sh in enumerate(show):
        k = R.kappa(sh, st, d["mu_minor"])
        week = k * (R.om_lp_return_level(st, T) / st["u_m_s"] - 1) ** 3 + (1 - sh) * d["phi"]
        col = BLUE[min(i + 1, len(BLUE) - 1)]
        ax.plot(T, week, color=col, lw=2)
        y_lab = week[-1] * (0.88 if abs(np.log10(week[-1] / cap(25))) < 0.04 else 1.0)   # clear the 25-crew line
        ax.text(T[-1] * 1.04, y_lab, f"s = {sh:.1f}", color=TEXT, fontsize=8, va="center")
    for n, ls in [(n_small, "--"), (25, "-")]:
        ax.axhline(cap(n), color=TEXT, lw=1.2, ls=ls)
        ax.text(22, cap(n) * 1.05, f"{n} technicians can repair {cap(n):.0f}/week", fontsize=8, color=TEXT, va="bottom")
    ax.axhline(d["phi"], color=GRAY, lw=1, ls=":")
    ax.text(22, d["phi"] * 1.05, f"current model: {d['phi']:.1f} failures every week", fontsize=8, color=TEXT2, va="bottom")
    ax.set_yscale("log")
    ax.set_ylim(12, 1600)
    ax.set_yticks([20, 50, 100, 200, 500, 1000]); ax.set_yticklabels(["20", "50", "100", "200", "500", "1,000"])
    ax.set_xscale("log")
    ax.set_xticks([1, 2, 5, 10, 25, 50, 100]); ax.set_xticklabels(["1", "2", "5", "10", "25", "50", "100"])
    ax.set_xlim(1, 140)
    ax.set_xlabel("Return period of the storm (years)")
    ax.set_ylabel("Minor failures in the storm's week")
    ax.set_title("Failures in the week of the T-year storm, by storm share s", loc="left")
    note(fig, "s = share of the 1,015 minor failures/yr that arrive in storms; storm damage ~ (v_peak/v98 - 1)^3 "
              f"(Klawa & Ulbrich 2003). Capacity = a ({s['H_eff']:.0f} + {s['o_max']:.0f} overtime) n / {s['l_m']:.1f} tech-h per repair with every inspection deferred, "
              f"at the storm-season access a = {a_storm:.2f}. Where a line rises above a crew's capacity, that storm leaves a backlog.")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(OUT / "storm_week_vs_crew.png")
    plt.close(fig)


def fig_v_vs_n(by_n, W, policy="no_advance"):
    df = by_n[by_n["policy"] == policy]
    fig, ax = plt.subplots(figsize=(8, 4.8))
    c = df[df["share"] == "constant"].set_index("n_tech")
    ax.plot(c.index, c["E_V"].clip(lower=100), color=GRAY, lw=1.5, ls="--")
    ends = [(np.log10(c["E_V"].iloc[-1]), "constant (current model)", TEXT2)]
    levels = [x for x in df["share"].unique() if x != "constant"]
    levels = sorted(levels, key=float)
    for i, sh in enumerate(levels):
        g = df[df["share"] == sh].set_index("n_tech")
        g = g[g["p_infeasible"] == 0]
        ax.plot(g.index, g["E_V"].clip(lower=100), color=BLUE[i], lw=2)
        ends.append((np.log10(g["E_V"].iloc[-1]), f"s = {float(sh):.1f}" + (" (Poisson, no storms)" if float(sh) == 0 else ""), TEXT))
    for (y0, lab, col), y in zip(ends, dodge([e[0] for e in ends], 0.11)):
        ax.text(40.4, 10 ** y, lab, fontsize=8, color=col, va="center")
    ax.axhline(W, color=TEXT, lw=1.2)
    ax.text(40.4, W * 1.08, f"wage W = ${W:,.0f}/yr\n(hire while E[V] is above)", fontsize=8, color=TEXT, va="bottom")
    ax.axvline(25, color=TEXT2, lw=1, ls=":")
    ax.text(25.3, 3.2e5, "25 = Rush Creek plan", fontsize=8, color=TEXT2)
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(money)
    ax.set_xlim(df["n_tech"].min(), 48.5)
    ax.set_xlabel("Technicians n")
    ax.set_ylabel("Expected value of one more technician, E[V(n)] ($/yr)")
    ax.set_title("Shadow-price value of one more technician vs crew size, by storm share", loc="left")
    note(fig, "Mean of the C4/C5 shadow prices over 2,000 simulated years per level; each line starts at the smallest crew "
              "that finishes the year's work in every simulated year. Policy: inspections may slip behind the plan but never run ahead of it.")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(OUT / "storm_shadow_price_vs_n.png")
    plt.close(fig)


def fig_v_vs_share(by_n, summ, W, policy="no_advance", crews=(10, 15, 20, 25)):
    df = by_n[(by_n["policy"] == policy) & (by_n["share"] != "constant")].copy()
    df["s"] = df["share"].astype(float)
    sm = summ[(summ["policy"] == policy) & (summ["share"] != "constant")].copy()
    sm["s"] = sm["share"].astype(float)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    cols = [BLUE[1], BLUE[3], BLUE[5], BLUE[7]]
    for col, n in zip(cols, crews):
        g = df[df["n_tech"] == n].sort_values("s")
        ax.plot(g["s"], g["E_V"].clip(lower=100), color=col, lw=2, marker="o", ms=4)
        ax.text(g["s"].iloc[-1] + 0.015, max(g["E_V"].iloc[-1], 100), f"n = {n}", fontsize=8, color=TEXT, va="center")
    ax.axhline(W, color=TEXT, lw=1.2)
    ax.text(0.61, W * 0.86, f"wage W = ${W:,.0f}/yr", fontsize=8, color=TEXT, va="top")
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(money)
    ax.set_xlim(-0.01, sm["s"].max() + 0.08)
    ticks = sm.sort_values("s")
    ax.set_xticks(ticks["s"])
    ax.set_xticklabels([f"{s:.1f}\nCV {cv:.1f}" for s, cv in zip(ticks["s"], ticks["weekly_cv"])], fontsize=8)
    ax.set_xlabel("Storm share s of minor failures (and weekly coefficient of variation)")
    ax.set_ylabel("E[V(n)] ($/yr)")
    ax.set_title("Value of one more technician as storm variability rises", loc="left")
    note(fig, "s = 0: Poisson arrivals, no storms (weekly CV 0.23). Mean annual failures fixed at 1,015 at every s. "
              "2,000 simulated years per point.")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(OUT / "storm_shadow_price_vs_share.png")
    plt.close(fig)


def main():
    st = R.load_storm()
    st["meta"] = json.loads(R.STORM_FILE.read_text())["meta"]
    inp = om_lp.load_inputs(boundary="cyclic")
    by_n = pd.read_csv(OUT / "storm_sensitivity_by_n.csv", dtype={"share": str})
    summ = pd.read_csv(OUT / "storm_sensitivity_summary.csv", dtype={"share": str})
    W = inp["s"]["W"]
    fig_return_levels(st)
    fig_storm_week(st, inp, R.CFG["storm_shares"], int(by_n["n_tech"].min()))
    fig_v_vs_n(by_n, W)
    fig_v_vs_share(by_n, summ, W)
    print("wrote", ", ".join(p.name for p in sorted(OUT.glob("storm_*.png"))))


if __name__ == "__main__":
    main()
