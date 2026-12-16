"""Near-anode study, step 4A: which drift dependence does the adjacency ellipse need? (DUNE VD)

The ellipse is a pre-filter on (cluster, flash) pairs. In data its size can depend
only on what is known for each pair: the time difference dT = t_cluster - t_flash
(the drift time the pair implies) and the cluster-flash Y-Z distance dR. For the
signal flash dT is the drift time; background flashes have dT spread over the
whole window, so every cluster pays the dT-averaged area.

Signal (coverage): the signal-only anode production (event-level OpFlash*, any
radius). An event is covered by r(dT) if a plane-0 signal flash with NHits >=
AdjOpFlashMinNHitCut and 0 <= dT <= T_DRIFT has dR < r(dT); the closest one
decides. No preselection (it needs the light map; 0.1% at 100 cm). Denominator:
the clustered events.

Background (cost): the 200 cm background production, max-charge cluster of each
event, plane-0 candidates with purity 0 that pass the preselection, per dT bin.
Their density is taken as uniform over the area covered by plane-0 flash
centroids, so the count for a radius r is the density times the disk area clipped
to that area, averaged over the clusters (beyond 200 cm, an extrapolation).

Shape families, compared on coverage vs background candidates per cluster:
    fixed       r
    linear      r_anode + (r_cathode - r_anode) dT / T_DRIFT
    resolution  max(r_min, n sigma(dT)), sigma = mean 16-84% half-width of the
                cluster-flash dY and dZ
    optimum     per dT bin, the radius that maximises coverage - lambda x background
                (Lagrange / Neyman-Pearson), lambda scanned: no shape does better

Shapes for the offline chain (ana_config adj_ellipse_dt / adj_ellipse_r, radii
linear in dT between the nodes) go to optimal_shapes.json.

Usage (from the repository root, ~/CERN/env active):
    python studies/anode/ellipse_shape.py [--inputs DIR] [--bkg FILE] [--out DIR]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import awkward as ak
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import uproot  # noqa: E402

import anode_adjacency as A  # noqa: E402

DEFAULT_BKG = A.DATA.parent / "with_bkg_3hits_v11_newcheat_ellipses200/SolarNuAnaMerged.root"
DEFAULT_OUT = A.DATA / "ellipse/shape"
T_DRIFT = 4048.7     # us, SolarNuAna driftLength / v (edge of the stored dT)
V_DRIFT = 0.1603963  # cm/us, configs/ana_config.json
R_PROD = 200.0       # cm, ellipse of the background production
R_GRID = np.arange(0.0, 1001.0, 5.0)
N_OPT_BINS = 13      # dT bins of the optimum, 50 cm of drift each
N_FINE_BINS = 65
QUANTILES = (0.68, 0.90, 0.95)
BUDGET_REFS = (100, 150, 200, 300, 400)  # fixed radii whose background sets the budgets
EXPORT = {200: (150, 200), 400: (200, 300, 400)}  # cap [cm] -> budgets (fixed radius) of the exported shapes
COLORS = {"optimum": "#000000", "fixed": A.COLORS[0], "linear": A.COLORS[1], "resolution": A.COLORS[2]}
BKG_BRANCHES = ["Event", "Charge", "Time", "RecoY", "RecoZ", "AdjOpFlashTime", "AdjOpFlashPlane", "AdjOpFlashNHits",
                "AdjOpFlashPur", "AdjOpFlashPreselection", "AdjOpFlashR", "AdjOpFlashRecoY", "AdjOpFlashRecoZ"]
PLANNED = {**{f"fixed{r}": ([0.0], [float(r)]) for r in (100, 150, 200, 250, 300, 400)},
           **{f"lin{a}_{c}": ([0.0, T_DRIFT], [float(a), float(c)])
              for a, c in ((200, 100), (200, 150), (300, 100), (400, 100), (400, 200))}}


def signal_table(inputs: Path):
    """Closest reachable plane-0 signal flash of every clustered event: dT, dY, dZ, plus the true drift."""
    truth, clus, cfg, _ = A.prepare(inputs)
    nmin, rmax = int(cfg["AdjOpFlashMinNHitCut"]), float(cfg["AdjOpFlashMaxPERatioCut"])
    index = {(int(f), int(e), int(g)): i for i, (f, e, g) in
             enumerate(zip(ak.to_numpy(clus.file), ak.to_numpy(clus.Event), ak.to_numpy(clus.Flag)))}
    rows = {k: [] for k in ("dt", "dy", "dz", "drift", "found")}
    n_late = 0
    for ev in truth:
        i = index.get((int(ev.file), int(ev.Event), int(ev.Flag)))
        if i is None:
            continue
        c = clus[i]
        ft, fy, fz, fn, fpe, fmax, pur, pl = (np.asarray(ev[k]) for k in (
            "OpFlashTime", "OpFlashY", "OpFlashZ", "OpFlashNHits", "OpFlashPE", "OpFlashMaxPE",
            "OpFlashPur", "OpFlashPlane"))
        dt = float(c.Time) - ft
        sig = (pur > 0) & (pl == 0) & (fn >= nmin) & (fmax / fpe <= rmax) & (dt >= 0)
        n_late += int(sig.any() and not np.any(sig & (dt <= T_DRIFT)))
        sig &= dt <= T_DRIFT
        dy, dz = float(c.RecoY) - fy, float(c.RecoZ) - fz
        rows["drift"].append(A.ANODE_X - float(ev.SignalParticleX))
        if sig.any():
            k = int(np.argmin(np.where(sig, dy**2 + dz**2, np.inf)))
            vals = (dt[k], dy[k], dz[k], True)
        else:
            vals = (np.nan, np.nan, np.nan, False)
        for key, v in zip(("dt", "dy", "dz", "found"), vals):
            rows[key].append(v)
    s = {k: np.asarray(v) for k, v in rows.items()}
    s["dr"] = np.hypot(s["dy"], s["dz"])
    return s, n_late


def background_table(path: Path):
    """Preselected plane-0 background candidates of the max-charge clusters (first on ties, as fm_maker)."""
    with uproot.open(path) as f:
        c = f["solarnuana/SolarNuAnaTree"].arrays(BKG_BRANCHES)
    ev, q = ak.to_numpy(c.Event), ak.to_numpy(c.Charge)
    starts = np.flatnonzero(np.r_[True, ev[1:] != ev[:-1]])
    ends = np.r_[starts[1:], len(ev)]
    c = c[np.asarray([s + int(np.argmax(q[s:e])) for s, e in zip(starts, ends)])]
    plane0 = c.AdjOpFlashPlane == 0
    bkg_all = plane0 & (c.AdjOpFlashPur == 0) & (c.AdjOpFlashNHits >= 3)
    bkg = bkg_all & c.AdjOpFlashPreselection
    dt = c.Time - c.AdjOpFlashTime
    return {"cy": ak.to_numpy(c.RecoY), "cz": ak.to_numpy(c.RecoZ),
            "dt": ak.to_numpy(ak.flatten(dt[bkg])), "dt_all": ak.to_numpy(ak.flatten(dt[bkg_all])), "dr": ak.to_numpy(ak.flatten(c.AdjOpFlashR[bkg])),
            "n100": ak.to_numpy(ak.sum(bkg & (c.AdjOpFlashR < 100), axis=1)),
            "n200": ak.to_numpy(ak.sum(bkg, axis=1)),
            "fy": ak.to_numpy(ak.flatten(c.AdjOpFlashRecoY[plane0])),
            "fz": ak.to_numpy(ak.flatten(c.AdjOpFlashRecoZ[plane0]))}


def clipped_areas(cy, cz, box, step=10.0):
    """Area [cm^2] of the disk of radius R_GRID around each cluster, clipped to box = (ymin, ymax, zmin, zmax)."""
    ymin, ymax, zmin, zmax = box
    yy, zz = (a.ravel() for a in np.meshgrid(np.arange(ymin + step / 2, ymax, step),
                                             np.arange(zmin + step / 2, zmax, step)))
    dr = R_GRID[1] - R_GRID[0]
    out = np.empty((len(cy), len(R_GRID)))
    for i, (y, z) in enumerate(zip(cy, cz)):
        idx = np.minimum(np.ceil(np.hypot(yy - y, zz - z) / dr).astype(int), len(R_GRID))
        out[i] = np.cumsum(np.bincount(idx, minlength=len(R_GRID) + 1)[:len(R_GRID)]) * step**2
    return out


class Model:
    """Coverage and expected background of any r(dT)."""

    def __init__(self, s, b, areas):
        self.s, self.n = s, len(s["found"])
        self.near = s["drift"] < 100
        self.area = areas.mean(axis=0)
        exposure = areas[:, np.searchsorted(R_GRID, R_PROD)].sum()
        self.fine_edges = np.linspace(0, T_DRIFT, N_FINE_BINS + 1)
        self.fine_centers = 0.5 * (self.fine_edges[1:] + self.fine_edges[:-1])
        self.rho_fine = np.histogram(b["dt"], self.fine_edges)[0] / exposure
        self.opt_edges = np.linspace(0, T_DRIFT, N_OPT_BINS + 1)
        self.opt_centers = 0.5 * (self.opt_edges[1:] + self.opt_edges[:-1])
        self.rho_opt = np.histogram(b["dt"], self.opt_edges)[0] / exposure

    def mean_area(self, r):
        return np.interp(r, R_GRID, self.area)

    def evaluate(self, radius_of_dt, sel=None):
        """radius_of_dt: function of dT [us] -> r [cm]. Returns coverage and near-anode coverage of the
        events in sel (default all), and the background per cluster."""
        s = self.s
        sel = np.ones(self.n, bool) if sel is None else sel
        r_ev = radius_of_dt(np.nan_to_num(s["dt"]))
        cov = s["found"] & (s["dr"] < r_ev)
        bkg = float(np.sum(self.rho_fine * self.mean_area(radius_of_dt(self.fine_centers))))
        return cov[sel].sum() / sel.sum(), cov[sel & self.near].sum() / (sel & self.near).sum(), bkg

    def step(self, radii):
        """Per-bin radii of the optimum as a function of dT (constant inside each bin)."""
        return lambda t: np.asarray(radii)[np.clip(np.digitize(t, self.opt_edges) - 1, 0, N_OPT_BINS - 1)]

    def optimum(self, cap=np.inf, sel=None, lambdas=np.logspace(-7, -1, 600)):
        """Per-bin radii maximising coverage - lambda x background (coverage of the events in sel); one row per lambda."""
        s = self.s
        sel = np.ones(self.n, bool) if sel is None else sel
        grid = R_GRID[R_GRID <= cap]
        ibin = np.digitize(np.nan_to_num(s["dt"]), self.opt_edges) - 1
        gain = np.stack([np.array([np.sum(sel & s["found"] & (ibin == j) & (s["dr"] < r)) for r in grid]) / sel.sum()
                         for j in range(N_OPT_BINS)])
        cost = self.rho_opt[:, None] * self.mean_area(grid)[None, :]
        rows = []
        for lam in lambdas:
            k = np.argmax(gain - lam * cost, axis=1)
            rows.append((float(gain[np.arange(N_OPT_BINS), k].sum()), float(cost[np.arange(N_OPT_BINS), k].sum()),
                         grid[k]))
        return rows


def frontier(points, budgets):
    """Best coverage with background <= budget; points: list of (coverage, background, params)."""
    out = []
    for bud in budgets:
        ok = [p for p in points if p[1] <= bud]
        out.append(max(ok, key=lambda p: p[0]) if ok else None)
    return out


def resolution(s, edges):
    centers = 0.5 * (edges[1:] + edges[:-1])
    ibin = np.digitize(np.nan_to_num(s["dt"]), edges) - 1
    sig = []
    for j in range(len(centers)):
        m = s["found"] & (ibin == j)
        half = [0.5 * np.diff(np.quantile(s[k][m], [0.16, 0.84]))[0] for k in ("dy", "dz")]
        sig.append(half)
    return centers, np.asarray(sig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inputs", type=Path, default=A.DEFAULT_INPUTS)
    parser.add_argument("--bkg", type=Path, default=DEFAULT_BKG)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    lines = []

    def log(text=""):
        print(text)
        lines.append(text)

    s, n_late = signal_table(args.inputs)
    b = background_table(args.bkg)
    box = (b["fy"].min(), b["fy"].max(), b["fz"].min(), b["fz"].max())
    areas = clipped_areas(b["cy"], b["cz"], box)
    m = Model(s, b, areas)

    log(f"Signal: {m.n} clustered events, {s['found'].sum()} with a reachable plane-0 signal flash "
        f"(NHits >= 3, 0 <= dT <= {T_DRIFT} us); {n_late} more only beyond {T_DRIFT} us.")
    log(f"Background: {len(b['cy'])} max-charge clusters; plane-0 flash centroids in "
        f"Y [{box[0]:.0f}, {box[1]:.0f}], Z [{box[2]:.0f}, {box[3]:.0f}] cm.")

    # --- background model checks ------------------------------------------------
    i200, i100 = np.searchsorted(R_GRID, R_PROD), np.searchsorted(R_GRID, 100.0)
    rho = len(b["dt"]) / areas[:, i200].sum()
    log("\nBackground per cluster (preselected, plane 0, purity 0): measured vs uniform-density model")
    log(f"  r < 100 cm: {b['n100'].mean():.2f} vs {rho * areas[:, i100].mean():.2f}")
    log(f"  r < 200 cm: {b['n200'].mean():.2f} vs {rho * areas[:, i200].mean():.2f}")
    rings = np.histogram(b["dr"], [0, 50, 100, 150, 200])[0] / len(b["cy"])
    pred = rho * np.diff(m.mean_area(np.array([0, 50, 100, 150, 200])))
    log("  rings 0-50/50-100/100-150/150-200 cm: measured " + " ".join(f"{x:.2f}" for x in rings)
        + ", model " + " ".join(f"{x:.2f}" for x in pred))
    edge = np.minimum.reduce([b["cy"] - box[0], box[1] - b["cy"], b["cz"] - box[2], box[3] - b["cz"]])
    for name, sel in (("cluster > 200 cm from the edge", edge > 200), ("cluster < 200 cm from the edge", edge <= 200)):
        log(f"  {name} ({sel.sum()}): measured {b['n200'][sel].mean():.2f}, model {rho * areas[sel, i200].mean():.2f}")
    log("  per dT bin, anode to cathode (r < 200 cm, per cluster):")
    for key, name in (("dt_all", "NHits >= 3"), ("dt", "preselected")):
        dens = np.histogram(b[key], m.opt_edges)[0] / len(b["cy"])
        log(f"    {name:12s} " + " ".join(f"{x:.2f}" for x in dens) + f"  (total {dens.sum():.1f})")

    # --- containment vs dT --------------------------------------------------------
    centers, sig = resolution(s, m.opt_edges)
    ibin = np.digitize(np.nan_to_num(s["dt"]), m.opt_edges) - 1
    log("\nClosest reachable signal flash vs implied drift v*dT [cm]: containment radii and sigma (cm)")
    log("  drift   events  " + "  ".join(f"r{int(q * 100)}" for q in QUANTILES) + "   sigY  sigZ")
    rq = []
    for j, c in enumerate(centers):
        sel = s["found"] & (ibin == j)
        q = np.quantile(s["dr"][sel], QUANTILES)
        rq.append(q)
        log(f"  {c * V_DRIFT:5.0f}  {sel.sum():6d}  " + "  ".join(f"{x:4.0f}" for x in q)
            + f"  {sig[j, 0]:5.0f} {sig[j, 1]:5.0f}")
    rq = np.asarray(rq)
    sigma = sig.mean(axis=1)

    # --- families --------------------------------------------------------------------
    fixed = [(*m.evaluate(lambda t, r=r: np.full_like(t, r)), r) for r in R_GRID]
    linear = [(*m.evaluate(lambda t, a=a, c=c: a + (c - a) * t / T_DRIFT), (a, c))
              for a in np.arange(50, 1001, 25) for c in np.arange(25, 401, 25)]
    res = [(*m.evaluate(lambda t, n=n, r0=r0: np.maximum(r0, n * np.interp(t, centers, sigma))), (n, r0))
           for n in np.arange(0.5, 6.01, 0.25) for r0 in np.arange(0, 301, 25)]
    opt_rows = m.optimum()
    log("\nReference fixed radii: coverage, coverage within 100 cm of the anode, background per cluster")
    budgets = {}
    for r in BUDGET_REFS:
        cov, near, bkg = fixed[int(np.searchsorted(R_GRID, r))][:3]
        budgets[r] = bkg
        log(f"  fixed {r:3d} cm: {cov:.3f}  {near:.3f}  {bkg:6.1f}")

    def best(points, bud):
        ok = [p for p in points if p[2] <= bud]
        return max(ok, key=lambda p: p[0]) if ok else None

    halves = [np.arange(m.n) % 2 == k for k in (0, 1)]
    opt_halves = [m.optimum(sel=h) for h in halves]

    def optimum_cv(bud):
        """Optimum fitted on one half of the events and tested on the other, averaged."""
        out = []
        for rows, other in zip(opt_halves, halves[::-1]):
            bo = max([row for row in rows if row[1] <= bud], key=lambda row: row[0])
            out.append(m.evaluate(m.step(bo[2]), sel=other)[0])
        return np.mean(out)

    log("\nBest shape of each family at the background of a fixed radius (coverage / near anode / bkg / params)")
    for r in BUDGET_REFS:
        bud = budgets[r] * 1.0001
        bl, br = best(linear, bud), best(res, bud)
        ok = [row for row in opt_rows if row[1] <= bud]
        bo = max(ok, key=lambda row: row[0])
        log(f"  budget of fixed {r} cm ({budgets[r]:.1f}):")
        log(f"    fixed      {fixed[int(np.searchsorted(R_GRID, r))][0]:.3f}")
        log(f"    linear     {bl[0]:.3f} / {bl[1]:.3f} / {bl[2]:5.1f}  r_anode {bl[3][0]:.0f}, r_cathode {bl[3][1]:.0f}")
        log(f"    resolution {br[0]:.3f} / {br[1]:.3f} / {br[2]:5.1f}  n {br[3][0]:.2f}, r_min {br[3][1]:.0f}")
        log(f"    optimum    {bo[0]:.3f} /   -   / {bo[1]:5.1f}  radii " + " ".join(f"{x:.0f}" for x in bo[2]))
        log(f"    optimum, fitted on half of the events and tested on the other: {optimum_cv(bud):.3f}")

    # --- exported shapes ---------------------------------------------------------------
    shapes = {}
    for cap, refs in EXPORT.items():
        rows = m.optimum(cap=cap)
        for r in refs:
            bud = budgets[r] * 1.0001
            bo = max([row for row in rows if row[1] <= bud], key=lambda row: row[0])
            nodes, radii = m.opt_centers, bo[2]
            cov, near, bkg = m.evaluate(lambda t: np.interp(t, nodes, radii))
            shapes[f"opt{cap}_b{r}"] = {"adj_ellipse_dt": [round(float(x), 1) for x in nodes],
                                        "adj_ellipse_r": [float(x) for x in radii],
                                        "coverage": round(cov, 4), "coverage_anode": round(near, 4),
                                        "background": round(bkg, 2)}
            bl = best([p for p in linear if max(p[3]) <= cap], bud)
            shapes[f"lin{cap}_b{r}"] = {"adj_ellipse_dt": [0.0, T_DRIFT], "adj_ellipse_r": [float(bl[3][0]), float(bl[3][1])],
                                        "coverage": round(bl[0], 4), "coverage_anode": round(bl[1], 4),
                                        "background": round(bl[2], 2)}
    log("\nExported shapes (node radii linear in dT between the nodes, as the offline option applies them)")
    for name, sh in shapes.items():
        log(f"  {name:12s} cov {sh['coverage']:.3f}  near anode {sh['coverage_anode']:.3f}  bkg {sh['background']:6.1f}  r "
            + " ".join(f"{x:.0f}" for x in sh["adj_ellipse_r"]))
    (args.out / "optimal_shapes.json").write_text(json.dumps(shapes, indent=1) + "\n")

    log("\nPlanned chain configurations (lin<anode>_<cathode>): coverage / near anode / background")
    configs = {}
    for name, (nodes, radii) in PLANNED.items():
        cov, near, bkg = m.evaluate(lambda t, n=nodes, r=radii: np.interp(t, n, r))
        log(f"  {name:12s} {cov:.3f} / {near:.3f} / {bkg:6.1f}")
        configs[name] = {"adj_ellipse_r": radii} if len(radii) == 1 else {"adj_ellipse_dt": nodes, "adj_ellipse_r": radii}
    for name, sh in shapes.items():
        configs[name] = {k: sh[k] for k in ("adj_ellipse_dt", "adj_ellipse_r")}
    (args.out / "scan_configs.json").write_text(json.dumps(configs, indent=1) + "\n")

    # --- figures -----------------------------------------------------------------------------
    x = centers * V_DRIFT
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for q, col, ls in zip(range(len(QUANTILES)), (COLORS["fixed"], COLORS["linear"], COLORS["resolution"]), ("-", "-", "-")):
        ax.plot(x, rq[:, q], color=col, lw=2, ls=ls, marker="o", ms=4, label=f"{int(QUANTILES[q] * 100)}% containment")
    ax.plot(x, sig[:, 0], color="#555555", lw=1.5, ls="--", label=r"$\sigma_Y$ (16-84% half-width)")
    ax.plot(x, sig[:, 1], color="#555555", lw=1.5, ls=":", label=r"$\sigma_Z$")
    ax.set_xlabel(r"implied drift distance from the anode, $v\,\Delta T$ [cm]")
    ax.set_ylabel("cluster-flash Y-Z distance [cm]")
    ax.set_xlim(0, 660)
    ax.set_ylim(0, None)
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(args.out / "containment_vs_dt.pdf")
    plt.close(fig)

    grid_b = np.linspace(0, 260, 521)
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    curves = {"optimum": [(row[0], row[1]) for row in opt_rows], "fixed": [p[:3:2] for p in fixed],
              "linear": [p[:3:2] for p in linear], "resolution": [p[:3:2] for p in res]}
    labels = {"optimum": "optimum (any $r(\\Delta T)$)", "fixed": "fixed", "linear": "linear in $\\Delta T$",
              "resolution": r"$\max(r_{\min}, n\,\sigma(\Delta T))$"}
    for key in ("fixed", "linear", "resolution", "optimum"):
        pts = [(c, bk) for c, bk in curves[key]]
        fr = [max([c for c, bk in pts if bk <= g], default=np.nan) for g in grid_b]
        ax.plot(grid_b, fr, color=COLORS[key], lw=2, ls="--" if key == "optimum" else "-", label=labels[key])
    for r in BUDGET_REFS:
        cov, _, bkg = fixed[int(np.searchsorted(R_GRID, r))][:3]
        ax.plot(bkg, cov, "o", color=COLORS["fixed"], ms=5)
        ax.annotate(f"{r} cm", (bkg, cov), textcoords="offset points", xytext=(4, -12), fontsize=8)
    ax.set_xlabel("background candidates per cluster (preselected, plane 0)")
    ax.set_ylabel("clustered events with a reachable signal flash inside")
    ax.set_xlim(0, 260)
    ax.set_ylim(0.45, 0.9)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(args.out / "coverage_vs_background.pdf")
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
    tt = np.linspace(0, T_DRIFT, 200)
    for ax, r in zip(axes, EXPORT[400]):
        bud = budgets[r] * 1.0001
        bl, br = best(linear, bud), best(res, bud)
        sh = shapes[f"opt400_b{r}"]
        ax.axhline(r, color=COLORS["fixed"], lw=2, label="fixed")
        ax.plot(tt * V_DRIFT, bl[3][0] + (bl[3][1] - bl[3][0]) * tt / T_DRIFT, color=COLORS["linear"], lw=2, label="best linear")
        ax.plot(tt * V_DRIFT, np.maximum(br[3][1], br[3][0] * np.interp(tt, centers, sigma)), color=COLORS["resolution"],
                lw=2, label="best resolution-scaled")
        ax.plot(np.asarray(sh["adj_ellipse_dt"]) * V_DRIFT, sh["adj_ellipse_r"], color=COLORS["optimum"], lw=2, ls="--",
                marker="o", ms=3, label="optimum (cap 400 cm)")
        ax.set_title(f"background of fixed {r} cm ({budgets[r]:.0f} per cluster)", fontsize=9)
        ax.set_xlabel(r"$v\,\Delta T$ [cm]")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("semi-axis [cm]")
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(args.out / "optimal_shapes.pdf")
    plt.close(fig)

    (args.out / "ellipse_shape_summary.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
