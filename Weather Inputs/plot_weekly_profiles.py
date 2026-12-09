"""Plot the reference-year weekly profiles (lp_weekly_inputs.csv) for slides and the report.
Two panels, one y-scale each: lost energy per turbine-hour, and usable share of working hours.
Bands are +/- 1 inter-annual standard deviation (2007-2014)."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
lp = pd.read_csv(HERE / "lp_weekly_inputs.csv")
cfg = {"blade_threshold": 0.5}

# palette: reference categorical slots 1-2 (light mode) and chart chrome
S1, S2 = "#257de0", "#f47230"
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 10,
                     "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.titlecolor": INK})

w = lp.week.to_numpy()
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 7.2), sharex=True, dpi=200)

def series(ax, y, sd, color, label, lo=None, hi=None):
    lo_ = y - sd if lo is None else np.clip(y - sd, lo, hi)
    hi_ = y + sd if hi is None else np.clip(y + sd, lo, hi)
    ax.fill_between(w, lo_, hi_, color=color, alpha=0.10, linewidth=0)
    ax.plot(w, y, color=color, lw=2, solid_capstyle="round", solid_joinstyle="round", label=label)
    ax.plot(w[-1], y[-1], "o", ms=6, color=color, mec="white", mew=1.5)

series(ax1, lp.e_full.to_numpy(), lp.e_full_sd.to_numpy(), S1, "All hours of the week (e_full)")
series(ax1, lp.e_access.to_numpy(), lp.e_access_sd.to_numpy(), S2, "Accessible working hours (e_access)")
ax1.set_ylim(0, 2.0)
ax1.set_ylabel("MWh per turbine-hour")
ax1.set_title("Energy lost per turbine-hour of downtime, V110-2.0 MW at 80 m (gross)", loc="left",
              fontsize=11.5, fontweight="semibold", pad=26)
i = int(lp.e_access.idxmin())
ax1.annotate(f"Week {lp.week[i]}: {lp.e_access[i]:.2f} MWh\n(calmest daytime hours)", xy=(lp.week[i], lp.e_access[i]),
             xytext=(lp.week[i] + 3.5, 0.18), color=INK, fontsize=9,
             arrowprops=dict(arrowstyle="-", color=AXIS, lw=1))
ax1.text(w[-1] + 0.8, lp.e_full.iloc[-1], f"{lp.e_full.iloc[-1]:.2f}", va="center", color=INK, fontsize=9)
ax1.text(w[-1] + 0.8, lp.e_access.iloc[-1], f"{lp.e_access.iloc[-1]:.2f}", va="center", color=INK, fontsize=9)

series(ax2, lp.a_t.to_numpy(), lp.a_t_sd.to_numpy(), S1, "Turbine access, wind limit 15 m/s (a_t)", 0, 1)
series(ax2, lp.b_t.to_numpy(), lp.b_t_sd.to_numpy(), S2, "Blade inspection, wind limit 12 m/s, dry, above 0 °C (b_t)", 0, 1)
ax2.axhline(cfg["blade_threshold"], color=AXIS, lw=1)
ax2.text(22, cfg["blade_threshold"] + 0.015, "blade-window threshold 0.5 (W_blade = 1 above)", color=INK2, fontsize=8.5)
ax2.set_ylim(0, 1.0)
ax2.set_ylabel("Share of working hours")
ax2.set_title("Usable share of crew working hours (07:00-17:00 local)", loc="left",
              fontsize=11.5, fontweight="semibold", pad=26)
ax2.text(w[-1] + 0.8, lp.a_t.iloc[-1], f"{lp.a_t.iloc[-1]:.2f}", va="center", color=INK, fontsize=9)
ax2.text(w[-1] + 0.8, lp.b_t.iloc[-1], f"{lp.b_t.iloc[-1]:.2f}", va="center", color=INK, fontsize=9)

# x axis: weeks, labelled at the week holding the 1st of each month
month_start_day = pd.date_range("2015-01-01", periods=12, freq="MS").dayofyear - 1
ticks = month_start_day // 7 + 1
ax2.set_xticks(ticks)
ax2.set_xticklabels(["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"])
ax2.set_xlim(0.5, 54.5)
ax2.set_xlabel("Week of the reference year (labels mark the week containing the 1st of each month)")

for ax in (ax1, ax2):
    ax.grid(axis="y", color=GRID, lw=1)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    leg = ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), frameon=False, fontsize=9,
                    labelcolor=INK, ncol=2, borderaxespad=0.2, handlelength=1.6)

fig.text(0.01, 0.005, "Source: NLR WIND Toolkit (wind, temperature, pressure at 100 m) and WTK-LED precipitation, "
         "76 + 28 grid points at Rush Creek I & II, CO, 2007-2014. Lines: 8-year mean per week; "
         "bands: +/-1 inter-annual SD.", fontsize=7.5, color=INK2)
fig.tight_layout(rect=(0, 0.02, 1, 1))
fig.savefig(HERE / "weekly_profiles.png", facecolor="white")
print("wrote weekly_profiles.png")
