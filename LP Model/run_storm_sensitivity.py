"""
Storm sensitivity: how the value of one more technician changes as minor failures arrive in bursts.

The baseline LP receives phi = mu_minor/52 = 19.5 minor failures every week. Here a share s of the
year's expected minor failures (the "storm share") arrives in storm bursts instead:

    failures in week t = Poisson((1 - s) * phi)                       background
                       + sum over storms in week t of Poisson(kappa * I)   storm bursts

Storms come from the peaks-over-threshold model in ../Weather Inputs/storm_evt.json: a seasonal
Poisson number of storms per week (22.5/yr above the 98th-percentile hub wind u), each with peak
excess Y ~ GPD(xi, sigma). Storm damage follows Klawa and Ulbrich's (2003) loss index
I = (v_peak/u - 1)^3 = (Y/u)^3, scaled by kappa = s * mu_minor / (lambda * E[I]) so that the expected
annual number of minor failures stays mu_minor for every s. s = 0 is pure Poisson noise; the
"constant" level is the current model.

For every level, the LP is solved on each sampled year for n_tech = n_lo..40 (n_lo = the smallest
crew that finishes the constant-arrival year), and we record Z*(n), the
shadow-price value of one more technician V(n) (C4 and C5 duals, as in run_crew_sweep.py), the
actual saving Z*(n-1) - Z*(n), overtime and backlog. Two policies:
    hindsight   the LP sees the whole year (wait-and-see; a lower bound on the value of technicians)
    no_advance  inspections may slip behind the constant-arrival plan for that crew but never run
                ahead of it, so the crew cannot clear inspections early because a storm is coming
The year is cyclic (b_0 = b_52) so a storm in December is not forced to be cleared by week 52.

Return periods: a crew of n can repair at most a_t (H_eff + o_max) n / l_m failures in week t with
every inspection deferred. The return period of the storm that overwhelms it is
    T(n) = 1 / sum_t lambda_t * P(kappa * I > a_t (H_eff + o_max) n / l_m - (1 - s) phi),
checked against the share of simulated LP years with any backlog.

    python run_storm_sensitivity.py [years_per_level]     (default 2000; about 1 min on 12 cores)
"""
from __future__ import annotations

import json
import sys
import time
from multiprocessing import Pool

import highspy
import numpy as np
import pandas as pd
from scipy import sparse, stats

import om_lp

OUT = om_lp.HERE / "results"
STORM_FILE = om_lp.HERE.parent / "Weather Inputs" / "storm_evt.json"
INF = highspy.kHighsInf

CFG = {
    "storm_shares": [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8],
    "years": 2000,                    # sampled years per level for the LP Monte Carlo
    "n_lo": None, "n_hi": 40,         # n_lo None = smallest crew that finishes the constant-arrival year
    "seed": 20261210,
    "workers": 12,
    "arrival_years": 100_000,         # arrival-only simulation for weekly-peak statistics
    "return_periods": [1, 2, 5, 10, 25, 50, 100],
    "report_n": [10, 15, 20, 25],     # n_lo is added to these
    "policies": ["hindsight", "no_advance"],
}


# ----------------------------------------------------------------------------------------------
# The LP in matrix form (same model as om_lp.build_model), re-solved warm with new right-hand sides
# ----------------------------------------------------------------------------------------------
class FastLP:
    def __init__(self, inp: dict, cyclic: bool = True, plan: dict | None = None):
        s, tk, T = inp["s"], inp["tasks"], inp["T"]
        K = list(tk.index)
        nK, nT = len(K), len(T)
        self.s, self.nK, self.nT, self.plan = s, nK, nT, plan
        a = np.array([inp["a"][t] for t in T])
        e_dn = np.array([inp["e_dn"][t] for t in T])
        e_bk = np.array([inp["e_bk"][t] for t in T])
        self.Y = lambda i, j: i * nT + j
        self.R = lambda j: nK * nT + j
        self.B = lambda j: (nK + 1) * nT + j
        self.O = lambda j: (nK + 2) * nT + j
        ncol = (nK + 3) * nT
        cost, ub = np.zeros(ncol), np.full(ncol, INF)
        for i, k in enumerate(K):
            for j, t in enumerate(T):
                cost[self.Y(i, j)] = s["pi"] * e_dn[j] * tk.loc[k, "d_k"]
                if t not in inp["W_k"][k]:
                    ub[self.Y(i, j)] = 0.0                                   # C2 as a bound
        for j in range(nT):
            cost[self.R(j)] = s["pi"] * e_dn[j] * s["d_m"]
            cost[self.B(j)] = s["pi"] * e_bk[j] * s["tau"]
            cost[self.O(j)] = s["w_o"]
        rows, cols, vals, lo, hi = [], [], [], [], []

        def add(entries, l, u):
            r = len(lo)
            for c, v in entries:
                rows.append(r); cols.append(c); vals.append(float(v))
            lo.append(l); hi.append(u)
            return r

        phi0 = inp["d"]["phi"]
        self.c1 = [add([(self.Y(i, j), 1.0) for j in range(nT)], tk.loc[k, "N_k"], tk.loc[k, "N_k"])
                   for i, k in enumerate(K)]
        self.c3 = []
        for j in range(nT):
            ent = [(self.B(j), 1.0), (self.R(j), 1.0)]
            if j > 0:
                ent.append((self.B(j - 1), -1.0))
            elif cyclic:
                ent.append((self.B(nT - 1), -1.0))
            self.c3.append(add(ent, phi0, phi0))
        if not cyclic:
            add([(self.B(nT - 1), 1.0)], 0.0, 0.0)                           # C3_end
        self.c4 = [add([(self.Y(i, j), tk.loc[k, "l_k"]) for i, k in enumerate(K)]
                       + [(self.R(j), s["l_m"]), (self.O(j), -1.0)], -INF, 0.0) for j in range(nT)]
        self.c5 = [add([(self.O(j), 1.0)], -INF, 0.0) for j in range(nT)]
        self.na = []
        if plan is not None:                                                  # no-advance rows
            for i in range(nK):
                for j in range(nT - 1):
                    self.na.append(add([(self.Y(i, jj), 1.0) for jj in range(j + 1)], -INF, INF))
        A = sparse.csc_matrix((vals, (rows, cols)), shape=(len(lo), ncol))
        lp = highspy.HighsLp()
        lp.num_col_, lp.num_row_ = ncol, len(lo)
        lp.col_cost_, lp.col_lower_, lp.col_upper_ = cost, np.zeros(ncol), ub
        lp.row_lower_, lp.row_upper_ = np.array(lo, float), np.array(hi, float)
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_ = A.indptr, A.indices, A.data
        lp.a_matrix_.num_col_, lp.a_matrix_.num_row_ = ncol, len(lo)
        self.h = highspy.Highs()
        self.h.setOptionValue("output_flag", False)
        self.h.passModel(lp)
        self.cap4, self.cap5 = a * s["H_eff"], a * s["o_max"]
        self.e_bk, self.a = e_bk, a
        self._c3 = np.array(self.c3, dtype=np.int32)
        self._c45 = np.array(self.c4 + self.c5, dtype=np.int32)
        self._na = np.array(self.na, dtype=np.int32)

    def set_phi(self, phi: np.ndarray):
        phi = np.asarray(phi, float)
        self.h.changeRowsBounds(len(self._c3), self._c3, phi, phi)

    def set_n(self, n: float):
        up = np.concatenate([self.cap4 * n, self.cap5 * n])
        self.h.changeRowsBounds(len(self._c45), self._c45, np.full(len(up), -INF), up)
        if self.plan is not None:
            cum = np.cumsum(self.plan[n], axis=1)[:, : self.nT - 1].ravel() + 1e-6
            self.h.changeRowsBounds(len(self._na), self._na, np.full(len(cum), -INF), cum)

    def solve(self) -> dict | None:
        self.h.run()
        if self.h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            self.h.clearSolver()                      # do not warm-start from an infeasible basis
            return None
        sol = self.h.getSolution()
        x, du = np.array(sol.col_value), np.array(sol.row_dual)
        nT, nK = self.nT, self.nK
        y = x[: nK * nT].reshape(nK, nT)
        b = x[(nK + 1) * nT:(nK + 2) * nT]
        o = x[(nK + 2) * nT:]
        on = b > 1e-6
        spell, run = 0, 0
        for v in np.concatenate([on, on]):            # cyclic: a spell may wrap past week 52
            run = run + 1 if v else 0
            spell = max(spell, run)
        return {
            "Z": self.h.getInfo().objective_function_value,
            # value of one more technician: C4/C5 duals (<= 0 in this minimisation) x their n-coefficient
            "V": float(-(du[self.c4] @ self.cap4 + du[self.c5] @ self.cap5)),
            "overtime_h": float(o.sum()),
            "backlog_tw": float(b.sum()),
            "backlog_cost": float((self.s["pi"] * self.e_bk * self.s["tau"] * b).sum()),
            "backlog_max": float(b.max()),
            "backlog_weeks": int(on.sum()),
            "backlog_spell": int(min(spell, nT)),
            "y": y,
        }


# ----------------------------------------------------------------------------------------------
# Storm arrivals
# ----------------------------------------------------------------------------------------------
def load_storm() -> dict:
    st = json.loads(STORM_FILE.read_text())
    st["lam_t"] = np.array([st["storm_rate_by_week"][str(t)] for t in range(1, 53)])
    st["E_I"] = st["damage_index"]["E_I_fitted"]
    return st


def kappa(share: float, st: dict, mu: float) -> float:
    """Expected minor failures per unit of damage index."""
    return share * mu / (st["lambda_per_yr"] * st["E_I"])


def _ppf(U, mean):
    mean = np.broadcast_to(np.asarray(mean, float), np.shape(U))
    out = np.zeros(np.shape(U))
    pos = mean > 0
    out[pos] = stats.poisson.ppf(np.clip(U[pos], 1e-12, 1 - 1e-12), mean[pos])
    return out


def sample_arrivals(n_years: int, shares: list[float], st: dict, phi: float, mu: float, seed: int):
    """Arrivals for every share from the same storms and uniforms (common random numbers), so the
    levels differ only in how much damage each storm carries."""
    rng = np.random.default_rng(seed)
    k = rng.poisson(st["lam_t"], size=(n_years, 52))
    yr, wk = np.nonzero(k)
    reps = k[yr, wk]
    yr, wk = np.repeat(yr, reps), np.repeat(wk, reps)
    Y = stats.genpareto.rvs(st["xi"], scale=st["sigma"], size=len(yr), random_state=rng)
    I = (Y / st["u_m_s"]) ** 3
    U_storm, U_bg = rng.random(len(yr)), rng.random((n_years, 52))
    out = {}
    for s in shares:
        arr = _ppf(U_bg, (1 - s) * phi)
        D = _ppf(U_storm, kappa(s, st, mu) * I)
        np.add.at(arr, (yr, wk), D)
        out[s] = arr
    storms = pd.DataFrame({"year": yr, "week": wk + 1, "Y": Y, "I": I})
    return out, storms


def arrival_stats(arr: np.ndarray, Ts: list[int]) -> dict:
    wk_max = arr.max(axis=1)
    d = {"weekly_mean": arr.mean(), "weekly_sd": arr.std(), "weekly_cv": arr.std() / arr.mean(),
         "dispersion_index": arr.var() / arr.mean(), "annual_sd": arr.sum(axis=1).std(),
         "peak_week_median": float(np.median(wk_max))}
    for T in Ts:
        d[f"peak_week_{T}yr"] = float(np.quantile(wk_max, 1 - 1 / T)) if T > 1 else float(wk_max.min())
    return d


# ----------------------------------------------------------------------------------------------
# Return periods (analytic, storm-by-storm)
# ----------------------------------------------------------------------------------------------
def overwhelm_rate(n: float, share: float, st: dict, inp: dict) -> float:
    """Storms per year that bring more failures in their week than n technicians can repair there
    (all inspections deferred, full overtime). Uses each storm's expected damage kappa * I."""
    s, d = inp["s"], inp["d"]
    a = np.array([inp["a"][t] for t in inp["T"]])
    room = a * (s["H_eff"] + s["o_max"]) * n / s["l_m"] - (1 - share) * d["phi"]
    if share == 0:
        return 0.0
    kap = kappa(share, st, d["mu_minor"])
    y_crit = st["u_m_s"] * np.cbrt(np.maximum(room, 0) / kap)            # excess wind that overwhelms
    p = np.where(room > 0, stats.genpareto.sf(y_crit, st["xi"], scale=st["sigma"]), 1.0)
    return float((st["lam_t"] * p).sum())


def storm_damage_at_T(T: float, share: float, st: dict, mu: float) -> float:
    rl = [r for r in st["return_levels"] if r["T_yr"] == T]
    x = rl[0]["v_peak_m_s"] if rl else om_lp_return_level(st, T)
    return kappa(share, st, mu) * (x / st["u_m_s"] - 1) ** 3


def om_lp_return_level(st, T):
    u, xi, sg, lam = st["u_m_s"], st["xi"], st["sigma"], st["lambda_per_yr"]
    return u + sg / xi * ((lam * T) ** xi - 1)


# ----------------------------------------------------------------------------------------------
# Monte Carlo worker
# ----------------------------------------------------------------------------------------------
_W = {}


def _init(plans: dict):
    inp = om_lp.load_inputs(boundary="cyclic")
    _W["hindsight"] = FastLP(inp, cyclic=True)
    _W["no_advance"] = FastLP(inp, cyclic=True, plan=plans)


def _run_year(job):
    policy, share, j, phi_t, ns = job
    m = _W[policy]
    m.set_phi(phi_t)
    rows = []
    for n in ns:
        m.set_n(n)
        r = m.solve()
        row = {"policy": policy, "share": share, "year": j, "n_tech": n, "feasible": r is not None}
        if r is not None:
            r.pop("y")
            row.update(r)
        rows.append(row)
    return rows


# ----------------------------------------------------------------------------------------------
# Checks
# ----------------------------------------------------------------------------------------------
def verify(inp_zero, inp_cyc, plans, ns, arrivals_example) -> list[str]:
    lines, ok = [], True

    def chk(name, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        lines.append(f"  [{'PASS' if cond else 'FAIL'}] {name}: {detail}")

    sweep = pd.read_csv(OUT / "crew_sweep.csv", index_col="n_tech")
    fz = FastLP(inp_zero, cyclic=False)
    fc = FastLP(inp_cyc, cyclic=True)
    errs, verrs, cyc = [], [], []
    for n in range(ns[0], 31):
        fz.set_n(n); rz = fz.solve()
        fc.set_n(n); rc = fc.solve()
        errs.append(abs(rz["Z"] - sweep.loc[n, "Z_star"]))
        verrs.append(abs(rz["V"] - sweep.loc[n, "V_n"]))
        cyc.append(abs(rc["Z"] - rz["Z"]))
    chk(f"Matrix LP = PuLP crew sweep Z*, n = {ns[0]}..30", max(errs) < 0.01, f"max |diff| ${max(errs):.4f}")
    chk(f"Matrix LP V(n) = PuLP V(n), n = {ns[0]}..30", max(verrs) < 1.0,
        f"max |diff| ${max(verrs):.2f} (duals can differ at degenerate optima)")
    chk("Cyclic year = zero-boundary year when arrivals are constant", max(cyc) < 0.01, f"max |diff| ${max(cyc):.4f}")
    fz.set_n(ns[0] - 1)
    chk(f"n = {ns[0] - 1} infeasible with constant arrivals (as in the crew sweep)",
        fz.solve() is None and sweep.loc[ns[0] - 1, "status"] != "Optimal", "")

    # one bursty year: matrix LP vs the PuLP model with phi_t and a cyclic boundary
    phi_t = arrivals_example
    diffs = []
    for n in [9, 15, 25]:
        fc.set_phi(phi_t); fc.set_n(n); r = fc.solve()
        res = om_lp.solve(om_lp.load_inputs(phi_t={t: phi_t[t - 1] for t in range(1, 53)}, boundary="cyclic"), n_tech=n)
        if r is None or res["status"] != "Optimal":      # both must agree on infeasibility
            diffs.append(0.0 if (r is None and res["status"] != "Optimal") else np.inf)
        else:
            diffs.append(abs(r["Z"] - res["budget"]["Z_star"]))
    chk("Bursty year: matrix LP = PuLP om_lp (phi_t, cyclic), n = 9, 15, 25", max(diffs) < 0.01,
        f"max |diff| ${max(diffs):.4f}; that year has {phi_t.sum():.0f} failures, peak week {phi_t.max():.0f}")

    fn = FastLP(inp_cyc, cyclic=True, plan=plans)
    d2 = []
    for n in ns:
        fn.set_n(n); r = fn.solve()
        fc.set_phi(np.full(52, inp_cyc["d"]["phi"])); fc.set_n(n); rc = fc.solve()
        d2.append(abs(r["Z"] - rc["Z"]) if r and rc else np.inf)
    chk("No-advance policy reproduces Z* when arrivals are constant (its own plan)", max(d2) < 0.05,
        f"max |diff| ${max(d2):.4f}")
    return lines, ok


# ----------------------------------------------------------------------------------------------
def main(n_years: int):
    t0 = time.time()
    OUT.mkdir(exist_ok=True)
    st = load_storm()
    inp_cyc = om_lp.load_inputs(boundary="cyclic")
    inp_zero = om_lp.load_inputs()
    s, d = inp_cyc["s"], inp_cyc["d"]
    W, mu, phi = s["W"], d["mu_minor"], d["phi"]
    shares, Ts = CFG["storm_shares"], CFG["return_periods"]

    # smallest crew that finishes the constant-arrival year: below it there is no inspection plan
    base = FastLP(inp_cyc, cyclic=True)
    n_lo = CFG["n_lo"]
    if n_lo is None:
        n_lo = int(s["n_min"])
        while True:
            base.set_n(n_lo)
            if base.solve() is not None:
                break
            n_lo += 1
            if n_lo > CFG["n_hi"]:
                raise SystemExit(f"no crew up to n_hi = {CFG['n_hi']} finishes the constant-arrival year")
    ns = list(range(n_lo, CFG["n_hi"] + 1))
    report_n = sorted({n_lo, *CFG["report_n"]})

    # inspection plan per crew size from the constant-arrival year (for the no-advance policy)
    plans = {}
    for n in ns:
        base.set_n(n)
        plans[n] = base.solve()["y"]

    arr_mc, storms_mc = sample_arrivals(n_years, shares, st, phi, mu, CFG["seed"])
    lines, ok = verify(inp_zero, inp_cyc, plans, ns, arr_mc[0.5][int(np.argmax(arr_mc[0.5].max(axis=1)))])
    print("Verification"); print("\n".join(lines))
    if not ok:
        raise SystemExit("verification failed")

    # arrival statistics (large arrival-only sample, different seed)
    arr_big, _ = sample_arrivals(CFG["arrival_years"], shares, st, phi, mu, CFG["seed"] + 1)
    astats = {"constant": arrival_stats(np.full((1, 52), phi), [1])}
    for sh in shares:
        astats[sh] = arrival_stats(arr_big[sh], Ts)
    del arr_big

    # Monte Carlo
    jobs = [(p, sh, j, arr_mc[sh][j], ns) for p in CFG["policies"] for sh in shares for j in range(n_years)]
    jobs += [(p, "constant", 0, np.full(52, phi), ns) for p in CFG["policies"]]
    with Pool(CFG["workers"], initializer=_init, initargs=(plans,)) as pool:
        res = pool.map(_run_year, jobs, chunksize=8)
    df = pd.DataFrame([r for rows in res for r in rows])
    df["share"] = df["share"].astype(str)
    df = df.sort_values(["policy", "share", "year", "n_tech"])
    df["dZ"] = df.groupby(["policy", "share", "year"])["Z"].shift(1) - df["Z"]   # saving from tech n
    df.to_csv(OUT / "storm_mc_years.csv.gz", index=False, float_format="%.4f")

    # aggregate by level and n
    g = df.groupby(["policy", "share", "n_tech"])
    by_n = pd.DataFrame({
        "p_infeasible": 1 - g["feasible"].mean(),
        "E_Z": g["Z"].mean(),
        "E_V": g["V"].mean(), "V_p10": g["V"].quantile(0.1), "V_p50": g["V"].median(), "V_p90": g["V"].quantile(0.9),
        "E_dZ": g["dZ"].mean(),
        "E_overtime_h": g["overtime_h"].mean(),
        "E_backlog_tw": g["backlog_tw"].mean(),
        "E_backlog_cost": g["backlog_cost"].mean(),
        # an infeasible year (work exceeds the crew's annual capacity) counts as a backlog year
        "p_backlog_year": g["backlog_weeks"].apply(lambda x: (x.fillna(52) > 0).mean()),
        "E_backlog_spell_given": g["backlog_spell"].apply(lambda x: x[x > 0].mean() if (x > 0).any() else 0.0),
        "years": g["year"].nunique(),
    }).reset_index()
    by_n["E_Z_plus_payroll"] = by_n["E_Z"] + W * by_n["n_tech"]
    by_n.loc[by_n["p_infeasible"] > 0, "E_Z_plus_payroll"] = np.nan
    by_n["T_backlog_MC_yr"] = np.where(by_n["p_backlog_year"] > 0, -1 / np.log(1 - by_n["p_backlog_year"].clip(upper=0.999999)), np.inf)
    by_n["T_overwhelm_yr"] = [
        (1 / r if (r := overwhelm_rate(n, float(sh), st, inp_cyc)) > 0 else np.inf) if sh != "constant" else np.inf
        for sh, n in zip(by_n["share"], by_n["n_tech"])]
    by_n.to_csv(OUT / "storm_sensitivity_by_n.csv", index=False, float_format="%.4f")

    # summary per level
    summ = []
    for (pol, sh), grp in by_n.groupby(["policy", "share"], sort=False):
        grp = grp.set_index("n_tech")
        feas = grp[grp["p_infeasible"] == 0]
        n_cost = int(feas["E_Z_plus_payroll"].idxmin())
        rule = [n for n in grp.index[1:] if grp.loc[n - 1, "E_V"] > W > grp.loc[n, "E_V"]]
        shv = float(sh) if sh != "constant" else None
        row = {"policy": pol, "share": sh, "n_cost_min": n_cost, "n_V_rule": rule[0] if rule else None,
               "smallest_always_feasible": int(feas.index.min()),
               "n_lo": n_lo, "p_infeasible_n_lo": grp.loc[n_lo, "p_infeasible"]}
        for n in report_n:
            row[f"E_V_{n}"] = grp.loc[n, "E_V"]
        row["E_cost_25_minus_cost_min"] = grp.loc[25, "E_Z_plus_payroll"] - grp.loc[n_cost, "E_Z_plus_payroll"]
        row["T_overwhelm_n_cost"] = grp.loc[n_cost, "T_overwhelm_yr"]
        row["T_overwhelm_25"] = grp.loc[25, "T_overwhelm_yr"]
        row["T_backlog_MC_25"] = grp.loc[25, "T_backlog_MC_yr"]
        row["p_backlog_year_25"] = grp.loc[25, "p_backlog_year"]
        a = astats[shv if shv is not None else "constant"]
        row.update({"weekly_cv": a["weekly_cv"], "dispersion_index": a["dispersion_index"],
                    "peak_week_10yr": a.get("peak_week_10yr", phi)})
        if shv:
            row["storm_10yr_failures"] = storm_damage_at_T(10, shv, st, mu)
            row["storm_100yr_failures"] = storm_damage_at_T(100, shv, st, mu)
        summ.append(row)
    summ = pd.DataFrame(summ)
    summ.to_csv(OUT / "storm_sensitivity_summary.csv", index=False, float_format="%.4f")

    # design storms: failures carried by the T-year storm, and the crew that absorbs it in its week
    rp = []
    for sh in [x for x in shares if x > 0]:
        for T in Ts:
            req = next((n for n in range(2, 200) if overwhelm_rate(n, sh, st, inp_cyc) <= 1 / T), None)
            rp.append({"share": sh, "T_yr": T, "storm_failures": storm_damage_at_T(T, sh, st, mu),
                       "crew_to_absorb_in_week": req})
    rp = pd.DataFrame(rp)
    rp.to_csv(OUT / "storm_return_periods.csv", index=False, float_format="%.3f")
    pd.DataFrame(astats).T.to_csv(OUT / "storm_arrival_stats.csv", float_format="%.4f")

    # report
    rep = []
    P = rep.append
    P(f"Storm sensitivity: {n_years} sampled years per level, n_tech = {ns[0]}..{ns[-1]}, W = ${W:,.0f}")
    P(f"Storm model: u = {st['u_m_s']:.2f} m/s, {st['lambda_per_yr']:.1f} storms/yr, GPD xi = {st['xi']:+.3f}, "
      f"sigma = {st['sigma']:.2f}; damage index (v/u - 1)^3, E[I] = {st['E_I']:.4f}")
    P("\nVerification"); rep.extend(lines)
    P("\nArrivals per level (100,000 simulated years):")
    P(pd.DataFrame(astats).T[["weekly_mean", "weekly_cv", "dispersion_index", "annual_sd", "peak_week_median",
                              "peak_week_10yr", "peak_week_100yr"]].round(2).to_string())
    cols = ["policy", "share", "weekly_cv", "n_cost_min", "n_V_rule", "smallest_always_feasible", "p_infeasible_n_lo"] + \
           [f"E_V_{n}" for n in report_n] +["T_overwhelm_n_cost", "T_overwhelm_25", "T_backlog_MC_25",
                                                      "E_cost_25_minus_cost_min"]
    P("\nSummary by level:")
    P(summ[cols].to_string(index=False, float_format=lambda x: f"{x:,.2f}"))
    P("\nDesign storms (crew that repairs the T-year storm's failures within its week):")
    P(rp.pivot(index="T_yr", columns="share", values="crew_to_absorb_in_week").to_string())
    P("\nFailures carried by the T-year storm:")
    P(rp.pivot(index="T_yr", columns="share", values="storm_failures").round(0).to_string())
    P(f"\nRun time {time.time() - t0:.0f} s")
    txt = "\n".join(rep)
    (OUT / "storm_sensitivity_report.txt").write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else CFG["years"])
