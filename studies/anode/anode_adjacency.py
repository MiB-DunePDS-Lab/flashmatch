"""Near-anode study, step 1: where clustered events lose their signal flash (DUNE VD).

Input: SolarNuAna outputs of the signal-only production made with duneana
fgalizzi_fm_debug (SaveOpFlashInfo, SaveAllOpHits, SaveTruePhotons, PE x purity
cheat), one ROOT file per reco2 input.

Population: events with signal kinetic energy < MaxSignalK (the MCTruthTree
entries). The cluster of an event is its largest-charge cluster in
SolarNuAnaTree, as fm_maker.  Trees are joined on (file, Event, Flag).

Coverage = the cluster has a target flash: a preselected plane-0 adjacent flash
with purity > 0 (flashmatch target_flash_index).  Events without a target are
classified by the furthest adjacency stage reached by any plane-0 signal flash
of the event (OpFlash*), in the order of SolarNuAna:
    time window   0 <= t_cluster - t_flash <= drift time
    ellipse       (dY/AdjOpFlashY)^2 + (dZ/AdjOpFlashZ)^2 <= 1 (cluster reco Y, Z vs flash Y, Z)
    NHits/ratio   NHits >= AdjOpFlashMinNHitCut and MaxPE/PE <= AdjOpFlashMaxPERatioCut
    preselection  AdjOpFlashPreselection (light-map PE window, read from the tree)
Events with no plane-0 signal flash are split into "membrane/end cap only" and
"no signal flash" (the upstream losses of step 2).

The offline emulation of time window, ellipse and NHits is checked against the
stored AdjOpFlash list before any scan: the plane-0 flashes passing time window
and ellipse must be exactly the stored plane-0 adjacent flashes.

Scans (offline, no preselection: it needs the light map): ellipse semi-axis,
AdjOpFlashMinNHitCut, AdjOpFlashMaxPERatioCut.

Usage (from the repository root, ~/CERN/env active):
    python studies/anode/anode_adjacency.py [--inputs DIR] [--out DIR]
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
import pandas as pd  # noqa: E402
import uproot  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
DATA = Path("/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM/anode")
DEFAULT_INPUTS = DATA / "prod"
DEFAULT_OUT = DATA / "adjacency"
GEOM = REPO / "configs/dunevd10kt.json"
CATHODE_X = -328.0
DRIFT_BINS = np.arange(0, 701, 50)
ENERGY_BINS = np.arange(0, 31, 3)
ELLIPSE_SCAN = [100, 150, 200, 300, 400, 600]
ELLIPSE_LINEAR_SCAN = [(100, 100), (100, 200), (100, 300), (100, 400), (150, 400)]  # (cathode, anode) [cm]
NHIT_SCAN = [3, 4, 5, 6, 8, 10]
RATIO_SCAN = [1.0, 0.8, 0.6, 0.5, 0.4, 0.3]

# Reference categorical palette (dataviz skill, validated light mode), fixed order.
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
CATEGORIES = ["covered", "preselection", "NHits/ratio", "ellipse", "time window",
              "membrane/end cap only", "no signal flash"]
CAT_COLORS = dict(zip(CATEGORIES, COLORS + ["#6a4ce2"]))

TRUTH = ["Event", "Flag", "SignalParticleE", "SignalParticleK", "SignalParticleX",
         "SignalParticleY", "SignalParticleZ", "OpFlashPE", "OpFlashPur", "OpFlashTime",
         "OpFlashPlane", "OpFlashNHits", "OpFlashMaxPE", "OpFlashX", "OpFlashY", "OpFlashZ"]
CLUSTER = ["Event", "Flag", "Charge", "Time", "TPC", "NHits", "RecoY", "RecoZ",
           "AdjOpFlashPE", "AdjOpFlashPur", "AdjOpFlashTime", "AdjOpFlashPlane",
           "AdjOpFlashNHits", "AdjOpFlashRecoY", "AdjOpFlashRecoZ", "AdjOpFlashPreselection",
           "MatchedOpFlashPE", "MatchedOpFlashPur"]


def load(inputs: Path, extra_truth: tuple = ()):
    truths, clusters, config = [], [], None
    for ifile, path in enumerate(sorted(inputs.glob("anode_f*.root"))):
        with uproot.open(path) as f:
            d = f["solarnuana"]
            if config is None:
                config = {k: d["ConfigTree"][k].array(library="np")[0] for k in d["ConfigTree"].keys()
                          if k.startswith(("AdjOpFlash", "OpFlashAlgo", "MaxSignalK"))}
            t = d["MCTruthTree"].arrays(TRUTH + list(extra_truth))
            c = d["SolarNuAnaTree"].arrays(CLUSTER)
        truths.append(ak.with_field(t, ifile, "file"))
        clusters.append(ak.with_field(c, ifile, "file"))
    return ak.concatenate(truths), ak.concatenate(clusters), config


def largest_charge_cluster(c: ak.Array) -> ak.Array:
    """Largest-charge cluster of each (file, Event, Flag); clusters of an event are consecutive."""
    key = np.stack([ak.to_numpy(c.file), ak.to_numpy(c.Event), ak.to_numpy(c.Flag)], axis=1)
    charge = ak.to_numpy(c.Charge)
    starts = np.flatnonzero(np.r_[True, np.any(key[1:] != key[:-1], axis=1)])
    ends = np.r_[starts[1:], len(key)]
    best = [s + int(np.argmax(charge[s:e])) for s, e in zip(starts, ends)]
    return c[np.asarray(best)]


def drift_time(c: ak.Array, anode_x: float) -> float:
    """Full drift time [us] from the cluster time vs true drift distance."""
    x = ak.to_numpy(c.SignalParticleX) if "SignalParticleX" in c.fields else None
    t = ak.to_numpy(c.Time)
    m = (t > 300) & np.isfinite(x)
    v = np.median((anode_x - x[m]) / t[m])
    return (anode_x - CATHODE_X) / v


def classify(truth: ak.Array, clus: ak.Array, cfg: dict, t_drift: float, semi_axis=None,
             min_nhit: int | None = None, max_ratio: float | None = None) -> pd.DataFrame:
    """semi_axis: None (fcl values), a number [cm], or (r_cathode, r_anode) [cm] for a
    semi-axis linear in the cluster drift time, r_anode at t = 0 and r_cathode at t = t_drift."""
    nmin = min_nhit or int(cfg["AdjOpFlashMinNHitCut"])
    rmax = max_ratio or float(cfg["AdjOpFlashMaxPERatioCut"])
    nominal = semi_axis is None and min_nhit is None and max_ratio is None
    rows = []
    cl_index = {(int(f), int(e), int(g)): i for i, (f, e, g) in
                enumerate(zip(ak.to_numpy(clus.file), ak.to_numpy(clus.Event), ak.to_numpy(clus.Flag)))}
    for ev in truth:
        row = {"file": int(ev.file), "event": int(ev.Event), "e_true": float(ev.SignalParticleK),
               "x_true": float(ev.SignalParticleX), "y_true": float(ev.SignalParticleY),
               "z_true": float(ev.SignalParticleZ)}
        pe, pur, pl = (np.asarray(ev[k]) for k in ("OpFlashPE", "OpFlashPur", "OpFlashPlane"))
        sig0 = (pur > 0) & (pl == 0)
        row["n_sig_flash_plane0"] = int(sig0.sum())
        row["n_sig_flash_other"] = int(((pur > 0) & (pl > 0)).sum())
        i = cl_index.get((row["file"], row["event"], int(ev.Flag)))
        row["has_cluster"] = i is not None
        if i is None:
            rows.append(row)
            continue
        c = clus[i]
        apur, apl, apre = (np.asarray(c[k]) for k in ("AdjOpFlashPur", "AdjOpFlashPlane", "AdjOpFlashPreselection"))
        row.update({"charge": float(c.Charge), "time": float(c.Time), "reco_y": float(c.RecoY),
                    "reco_z": float(c.RecoZ), "nhits": int(c.NHits)})
        row["target"] = bool(np.any(apre & (apl == 0) & (apur > 0)))
        if semi_axis is None:
            ay, az = float(cfg["AdjOpFlashY"]), float(cfg["AdjOpFlashZ"])
        elif isinstance(semi_axis, tuple):
            r_cath, r_anode = semi_axis
            ay = az = r_anode + (r_cath - r_anode) * min(max(row["time"] / t_drift, 0.0), 1.0)
        else:
            ay = az = float(semi_axis)

        ft, fy, fz = (np.asarray(ev[k]) for k in ("OpFlashTime", "OpFlashY", "OpFlashZ"))
        fn, fmax = np.asarray(ev.OpFlashNHits), np.asarray(ev.OpFlashMaxPE)
        dt = row["time"] - ft
        p_time = (dt >= 0) & (dt <= t_drift)
        r2 = ((row["reco_y"] - fy) / ay) ** 2 + ((row["reco_z"] - fz) / az) ** 2
        p_ell = p_time & (r2 <= 1)
        p_nhit = p_ell & (fn >= nmin) & (fmax / pe <= rmax)

        if nominal:
            # stored plane-0 adjacent flashes vs emulated time window + ellipse
            stored = {(round(float(a), 3), round(float(b), 3)) for a, b, p in
                      zip(c.AdjOpFlashPE, c.AdjOpFlashTime, apl) if p == 0}
            emulated = {(round(float(a), 3), round(float(b), 3)) for a, b in zip(pe[p_ell & (pl == 0)], ft[p_ell & (pl == 0)])}
            row["emulation_ok"] = stored == emulated

        row["adj_nhit_sig"] = bool(np.any(p_nhit & sig0))
        row["n_cand_plane0"] = int(np.sum(p_nhit & (pl == 0)))
        if row["target"] if nominal else row["adj_nhit_sig"]:
            cat = "covered"
        elif np.any(p_nhit & sig0):
            cat = "preselection"
        elif np.any(p_ell & sig0):
            cat = "NHits/ratio"
        elif np.any(p_time & sig0):
            cat = "ellipse"
        elif sig0.any():
            cat = "time window"
        elif row["n_sig_flash_other"]:
            cat = "membrane/end cap only"
        else:
            cat = "no signal flash"
        row["category"] = cat
        if sig0.any():
            # closest plane-0 signal flash in the ellipse metric, and the largest signal-PE one
            k = int(np.argmin(np.where(sig0, r2, np.inf)))
            row.update({"dy_closest": row["reco_y"] - fy[k], "dz_closest": row["reco_z"] - fz[k],
                        "r_closest": float(np.sqrt(r2[k]))})
            b = int(np.argmax(np.where(sig0, pe * pur, -1)))
            row.update({"best_pe": float(pe[b]), "best_pur": float(pur[b]), "best_nhits": int(fn[b]),
                        "best_y": float(fy[b]), "best_z": float(fz[b]), "best_dt": float(dt[b])})
        rows.append(row)
    return pd.DataFrame(rows)


def binned_fraction(x, mask, bins):
    idx = np.digitize(x, bins) - 1
    n = np.array([np.sum(idx == i) for i in range(len(bins) - 1)])
    k = np.array([np.sum(mask[idx == i]) for i in range(len(bins) - 1)])
    frac = np.divide(k, n, out=np.full(len(n), np.nan), where=n > 0)
    err = np.sqrt(np.divide(frac * (1 - frac), n, out=np.full(len(n), np.nan), where=n > 0))
    return frac, err, n


def plot_categories(df: pd.DataFrame, var: str, bins, label: str, pdf: PdfPages, out: Path, name: str):
    d = df[df.has_cluster]
    centers = 0.5 * (bins[1:] + bins[:-1])
    width = np.diff(bins) - 4
    fig, ax = plt.subplots(figsize=(8, 4.8))
    bottom = np.zeros(len(centers))
    for cat in CATEGORIES:
        frac, _, n = binned_fraction(d[var].to_numpy(), (d.category == cat).to_numpy(), bins)
        frac = np.nan_to_num(frac)
        ax.bar(centers, frac, width=width, bottom=bottom, color=CAT_COLORS[cat], label=cat,
               edgecolor="white", linewidth=1)
        bottom += frac
    for c, nn in zip(centers, n):
        ax.text(c, 1.01, str(nn), ha="center", va="bottom", fontsize=7, color="#555555")
    ax.set_xlabel(label)
    ax.set_ylabel("fraction of clustered events")
    ax.set_ylim(0, 1.08)
    ax.set_title("Largest-charge cluster: target flash or first lost stage (numbers: events per bin)", fontsize=10)
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=8, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / f"{name}.pdf")
    pdf.savefig(fig)
    plt.close(fig)


def plot_ellipse_losses(df: pd.DataFrame, cfg: dict, pdf: PdfPages, out: Path):
    lost = df[df.category == "ellipse"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4))
    ax = axes[0]
    ax.scatter(lost.dz_closest, lost.dy_closest, s=8, color=COLORS[1], alpha=0.6, linewidths=0)
    t = np.linspace(0, 2 * np.pi, 200)
    ax.plot(float(cfg["AdjOpFlashZ"]) * np.cos(t), float(cfg["AdjOpFlashY"]) * np.sin(t), color="#333333", lw=1.5,
            label="nominal ellipse")
    ax.set_xlabel("cluster Z - flash Z [cm]")
    ax.set_ylabel("cluster Y - flash Y [cm]")
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_title("Lost at the ellipse: closest plane-0 signal flash", fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    ax = axes[1]
    d = anode_drift(lost)
    ax.scatter(d, lost.r_closest, s=8, color=COLORS[1], alpha=0.6, linewidths=0)
    ax.axhline(1, color="#333333", lw=1)
    ax.set_xlabel("true drift distance [cm]")
    ax.set_ylabel("normalised distance of the closest signal flash")
    ax.set_yscale("log")
    for a in axes:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / "ellipse_losses.pdf")
    pdf.savefig(fig)
    plt.close(fig)


def plot_position_resolution(df: pd.DataFrame, pdf: PdfPages, out: Path):
    d = df[df.has_cluster & df.best_pe.notna()].copy()
    d["drift"] = anode_drift(d)
    idx = np.digitize(d.drift, DRIFT_BINS) - 1
    centers = 0.5 * (DRIFT_BINS[1:] + DRIFT_BINS[:-1])
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True)
    for ax, coord in zip(axes, ["y", "z"]):
        for (label, col, color) in [("signal flash - true", f"best_{coord}", COLORS[0]),
                                    ("cluster reco - true", f"reco_{coord}", COLORS[1])]:
            res = (d[col] - d[f"{coord}_true"]).to_numpy()
            med, lo, hi = [], [], []
            for i in range(len(centers)):
                r = res[idx == i]
                if len(r) < 10:
                    med.append(np.nan); lo.append(np.nan); hi.append(np.nan)
                    continue
                q = np.percentile(r, [16, 50, 84])
                lo.append(q[0]); med.append(q[1]); hi.append(q[2])
            ax.plot(centers, med, color=color, lw=2, marker="o", ms=4, label=f"{label} (median)")
            ax.fill_between(centers, lo, hi, color=color, alpha=0.18, linewidth=0, label=f"{label} (16-84%)")
        ax.axhline(0, color="#999999", lw=0.8)
        ax.set_xlabel("true drift distance [cm]")
        ax.set_title(f"{coord.upper()} residual", fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("residual [cm]")
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "position_resolution.pdf")
    pdf.savefig(fig)
    plt.close(fig)


def plot_scan(curves: dict, title: str, legend_title: str, pdf: PdfPages, out: Path, name: str):
    centers = 0.5 * (DRIFT_BINS[1:] + DRIFT_BINS[:-1])
    fig, ax = plt.subplots(figsize=(8, 4.6))
    for color, (label, (frac, err)) in zip(COLORS, curves.items()):
        ax.errorbar(centers, frac, yerr=err, color=color, lw=2, marker="o", ms=4, capsize=0, label=label)
    ax.set_xlabel("true drift distance [cm]")
    ax.set_ylabel("fraction of clustered events")
    ax.set_ylim(0, 1.02)
    ax.set_title(title, fontsize=10)
    ax.legend(title=legend_title, frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / f"{name}.pdf")
    pdf.savefig(fig)
    plt.close(fig)


ANODE_X = float(json.loads(GEOM.read_text())["anode_x"])


def anode_drift(df: pd.DataFrame):
    return ANODE_X - df.x_true


def prepare(inputs: Path, extra_truth: tuple = ()):
    """Truth events, their largest-charge clusters (with the true X), the config and the drift time."""
    truth, clusters, cfg = load(inputs, extra_truth)
    clus = largest_charge_cluster(clusters)
    xs = {(int(f), int(e), int(g)): float(x) for f, e, g, x in
          zip(truth.file, truth.Event, truth.Flag, truth.SignalParticleX)}
    clus = ak.with_field(clus, [xs.get((int(f), int(e), int(g)), np.nan)
                                for f, e, g in zip(clus.file, clus.Event, clus.Flag)], "SignalParticleX")
    return truth, clus, cfg, drift_time(clus, ANODE_X)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inputs", type=Path, default=DEFAULT_INPUTS)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    truth, clus, cfg, t_drift = prepare(args.inputs)

    df = classify(truth, clus, cfg, t_drift)
    df["drift"] = anode_drift(df)
    df.to_csv(args.out / "anode_events.csv", index=False)

    lines = [f"inputs: {args.inputs} ({int(ak.max(truth.file)) + 1} files)",
             f"config: " + ", ".join(f"{k}={v}" for k, v in sorted(cfg.items())),
             f"events (K < MaxSignalK): {len(df)}; with a cluster: {int(df.has_cluster.sum())}",
             f"estimated full drift time: {t_drift:.0f} us",
             f"emulation check (plane-0 adjacent list reproduced): "
             f"{int(df.emulation_ok.sum())} / {int(df.emulation_ok.notna().sum())}",
             "", "category fractions (clustered events), all / drift < 100 cm / drift > 500 cm:"]
    d = df[df.has_cluster]
    for cat in CATEGORIES:
        f_all = np.mean(d.category == cat)
        f_an = np.mean(d[d.drift < 100].category == cat)
        f_ca = np.mean(d[d.drift > 500].category == cat)
        lines.append(f"  {cat:24s} {f_all:6.3f} {f_an:6.3f} {f_ca:6.3f}")

    curves_r, curves_n, curves_q = {}, {}, {}
    for r in ELLIPSE_SCAN:
        s = classify(truth, clus, cfg, t_drift, semi_axis=r)
        s = s[s.has_cluster]
        fr, er, _ = binned_fraction((ANODE_X - s.x_true).to_numpy(), s.adj_nhit_sig.to_numpy(), DRIFT_BINS)
        curves_r[f"{r} cm"] = (fr, er)
        lines.append(f"ellipse {r:4d} cm: adjacent signal flash (no presel.) {s.adj_nhit_sig.mean():.3f}, "
                     f"drift<100: {s[(ANODE_X - s.x_true) < 100].adj_nhit_sig.mean():.3f}, "
                     f"plane-0 candidates/cluster {s.n_cand_plane0.mean():.2f}")
    curves_l = {}
    for rc, ra in ELLIPSE_LINEAR_SCAN:
        s = classify(truth, clus, cfg, t_drift, semi_axis=(rc, ra))
        s = s[s.has_cluster]
        curves_l[f"{rc} -> {ra} cm"] = binned_fraction((ANODE_X - s.x_true).to_numpy(), s.adj_nhit_sig.to_numpy(), DRIFT_BINS)[:2]
        lines.append(f"ellipse cathode {rc} -> anode {ra} cm: adjacent signal flash (no presel.) {s.adj_nhit_sig.mean():.3f}, "
                     f"drift<100: {s[(ANODE_X - s.x_true) < 100].adj_nhit_sig.mean():.3f}, "
                     f"plane-0 candidates/cluster {s.n_cand_plane0.mean():.2f}")
    for n in NHIT_SCAN:
        s = classify(truth, clus, cfg, t_drift, min_nhit=n)
        s = s[s.has_cluster]
        curves_n[f">= {n}"] = binned_fraction((ANODE_X - s.x_true).to_numpy(), s.adj_nhit_sig.to_numpy(), DRIFT_BINS)[:2]
        lines.append(f"NHits >= {n:2d}: adjacent signal flash (no presel.) {s.adj_nhit_sig.mean():.3f}, "
                     f"drift<100: {s[(ANODE_X - s.x_true) < 100].adj_nhit_sig.mean():.3f}")
    for q in RATIO_SCAN:
        s = classify(truth, clus, cfg, t_drift, max_ratio=q)
        s = s[s.has_cluster]
        curves_q[f"<= {q}"] = binned_fraction((ANODE_X - s.x_true).to_numpy(), s.adj_nhit_sig.to_numpy(), DRIFT_BINS)[:2]
        lines.append(f"MaxPE/PE <= {q:.1f}: adjacent signal flash (no presel.) {s.adj_nhit_sig.mean():.3f}, "
                     f"drift<100: {s[(ANODE_X - s.x_true) < 100].adj_nhit_sig.mean():.3f}")

    (args.out / "anode_adjacency_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    with PdfPages(args.out / "anode_adjacency.pdf") as pdf:
        plot_categories(df, "drift", DRIFT_BINS, "true drift distance [cm]", pdf, args.out, "categories_vs_drift")
        plot_categories(df, "e_true", ENERGY_BINS, "true kinetic energy [MeV]", pdf, args.out, "categories_vs_energy")
        plot_ellipse_losses(df, cfg, pdf, args.out)
        plot_position_resolution(df, pdf, args.out)
        plot_scan(curves_r, "Adjacent plane-0 signal flash with NHits cut (no preselection)", "Y, Z semi-axis",
                  pdf, args.out, "scan_ellipse")
        plot_scan(curves_l, "Semi-axis linear in the cluster drift time (no preselection)", "cathode -> anode",
                  pdf, args.out, "scan_ellipse_linear")
        plot_scan(curves_n, "Adjacent plane-0 signal flash, nominal ellipse (no preselection)", "NHits",
                  pdf, args.out, "scan_nhits")
        plot_scan(curves_q, "Adjacent plane-0 signal flash, nominal ellipse (no preselection)", "MaxPE / PE",
                  pdf, args.out, "scan_maxpe_ratio")


if __name__ == "__main__":
    main()
