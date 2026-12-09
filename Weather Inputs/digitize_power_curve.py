"""
Digitize the Vestas V110-2.0 MW power curve from the vector drawing in the
Vestas "V110-2.0 MW Facts & figures" brochure page, and check it against the
annual-energy-production (AEP) chart printed on the same brochure.

Source PDF: EDP Renewables, Arkwright Summit Wind Farm application, Exhibit 7
"Drawings and Specifications for Vestas V-110 Turbine" (reproduces the Vestas
2 MW platform brochure), PDF page 11 (power curve) and page 10 (AEP chart).
https://www.edp.com/sites/default/files/document/2025-04/Arkwright-Summit-ArkwrightApplication_Exhibit7_DrawingsandSpecificationsforVestasV110.pdf

The power curve in that brochure is a vector Bezier path, not a picture, so its
control points can be read exactly from the PDF content stream. The numbers
below are transcribed from that stream (page 11). Brochure assumptions: Mode 0,
standard air density 1.225 kg/m3, wind speed at hub height, one turbine,
100% availability, 0% losses.

Output: power_curve_V110-2.0MW.csv  (wind_speed_m_s, power_kW), 0.5 m/s bins.
"""
from pathlib import Path
import math
import numpy as np

HERE = Path(__file__).resolve().parent

# ---- Axis calibration (from the chart's own grid lines in the PDF) ----------
# Vertical grid lines: x = 68.329 (0 m/s) ... 553.053 (30 m/s), 31 lines.
X0, X30 = 68.329, 553.053
# Horizontal grid lines: y = 289.304 (0 kW) ... 538.753 (2,200 kW), 12 lines.
Y0, Y2200 = 289.304, 538.753
def to_ms(x):  return (x - X0) / (X30 - X0) * 30.0
def to_kW(y):  return (y - Y0) / (Y2200 - Y0) * 2200.0

# ---- Curve path (stroked in Vestas blue, 1.5 pt), translated by cm ----------
OX, OY = 117.1529, 292.1309
# PDF path operators: m = moveto, c = curveto, v = curveto with 1st control
# point = current point, y = curveto with 2nd control point = end point, l = line.
PATH = [
    ("m", (0, 0)),
    ("v", (11.922, 9.25), (16.125, 13.756)),
    ("c", (20.327, 18.263), (27.385, 26.423), (32.076, 32.973)),
    ("c", (36.768, 39.522), (44.241, 51.862), (48.087, 59.44)),
    ("c", (51.934, 67.019), (59.144, 82.98), (64.326, 99.307)),
    ("y", (69.509, 115.633), (80.585, 149.72)),
    ("v", (93.046, 187.633), (97.151, 199.326)),
    ("c", (101.257, 211.019), (109.145, 219.043), (113.276, 220.94)),
    ("c", (118.463, 223.321), (125.254, 223.449), (129.575, 223.661)),
    ("y", (133.895, 223.874), (145.392, 223.941)),
    ("l", (274.595, 223.942)),
]

def sample_path(n_per_seg=400):
    pts = []
    cur = None
    for op, *args in PATH:
        if op == "m":
            cur = np.array(args[0], float); pts.append(cur.copy()); continue
        if op == "l":
            end = np.array(args[0], float)
            for t in np.linspace(0, 1, n_per_seg)[1:]:
                pts.append(cur + t * (end - cur))
            cur = end; continue
        if op == "c":
            p1, p2, p3 = (np.array(a, float) for a in args)
        elif op == "v":
            p1 = cur.copy(); p2, p3 = (np.array(a, float) for a in args)
        elif op == "y":
            p1, p3 = (np.array(a, float) for a in args); p2 = p3.copy()
        p0 = cur
        for t in np.linspace(0, 1, n_per_seg)[1:]:
            b = ((1 - t) ** 3) * p0 + 3 * ((1 - t) ** 2) * t * p1 + 3 * (1 - t) * t ** 2 * p2 + t ** 3 * p3
            pts.append(b)
        cur = p3
    pts = np.array(pts)
    return to_ms(pts[:, 0] + OX), to_kW(pts[:, 1] + OY)

def build_curve():
    v_dense, p_dense = sample_path()
    order = np.argsort(v_dense)
    v_dense, p_dense = v_dense[order], p_dense[order]
    v_in, v_out = v_dense.min(), v_dense.max()
    bins = np.arange(0.0, 25.01, 0.5)
    p = np.interp(bins, v_dense, p_dense)
    p[(bins < 3.0) | (bins > 20.0)] = 0.0     # cut-in 3 m/s, cut-out 20 m/s (Vestas spec 0051-0155)
    p = np.clip(np.round(p, 1), 0, 2000.0)
    return bins, p, v_in, v_out, p_dense.max()

def rayleigh_aep(bins, p, vmean, dv=0.01):
    """AEP (MWh) for one turbine, Weibull k=2 (Rayleigh) at hub height, 0% losses."""
    v = np.arange(0, 30, dv)
    c = 2 * vmean / math.sqrt(math.pi)                    # Weibull scale for k = 2
    pdf = (2 / c) * (v / c) * np.exp(-(v / c) ** 2)
    pw = np.interp(v, bins, p)
    pw[(v < 3.0) | (v > 20.0)] = 0.0
    return float(np.sum(pw * pdf) * dv * 8760 / 1000)

if __name__ == "__main__":
    bins, p, v_in, v_out, pmax = build_curve()
    print(f"Digitized path spans {v_in:.2f}-{v_out:.2f} m/s, plateau {pmax:.1f} kW (rated 2,000 kW)")
    out = HERE / "power_curve_V110-2.0MW.csv"
    with open(out, "w", newline="") as f:
        f.write("wind_speed_m_s,power_kW\n")
        for v, pk in zip(bins, p):
            f.write(f"{v:.1f},{pk:.1f}\n")
    print("wrote", out.name)

    # AEP chart on brochure page 10: polyline from (345.3011, 247.4028) with
    # offsets (0,0) (36.474,8.688) (73.808,16.996) (110.808,24.589);
    # y-axis ticks 0 MWh at 182.9731, 10,000 MWh at 282.4966.
    y_pts = 247.4028 + np.array([0, 8.688, 16.996, 24.589])
    aep_brochure = (y_pts - 182.9731) / (282.4966 - 182.9731) * 10000
    print("\nAEP check (Rayleigh k=2, 1.225 kg/m3, 0% losses):")
    print(" mean v | brochure MWh | from digitized curve | diff")
    for vm, a_b in zip([6.0, 6.5, 7.0, 7.5], aep_brochure):
        a_c = rayleigh_aep(bins, p, vm)
        print(f"  {vm:4.1f}  |   {a_b:7.0f}    |      {a_c:7.0f}         | {100*(a_c/a_b-1):+.1f}%")
