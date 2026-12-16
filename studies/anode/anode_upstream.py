"""Near-anode study, step 2: light -> OpHits -> flash, upstream of the adjacency.

Uses SaveTruePhotons (detected signal photons per OpDet, |t| < 1 ms) and
SaveAllOpHits (every OpHit with purity and flash membership) of the signal-only
production.  OpDets are identified by their position (unique per OpDet); the
cathode (plane 0) OpDets sit at X = -328 cm.

Per clustered event (largest-charge cluster, as step 1), on the cathode:
    photons      signal photons detected by the cathode OpDets
    hit OpDets   cathode OpDets with a signal OpHit
    clustered    signal cathode OpHits inside a flash
    flash >= 3   plane-0 signal flash with NHits >= AdjOpFlashMinNHitCut
    target       target flash (step 1 coverage)
For the events that step 1 labels "NHits/ratio", "membrane/end cap only" and
"no signal flash", the first upstream stage that fails.  Per OpDet: the
probability of a signal OpHit versus the number of detected signal photons
(the OpHit-finder threshold).

Usage (from the repository root, ~/CERN/env active):
    python studies/anode/anode_upstream.py [--inputs DIR] [--out DIR]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import awkward as ak
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

import anode_adjacency as A  # noqa: E402

EXTRA = ["AllOpHitPE", "AllOpHitPur", "AllOpHitPlane", "AllOpHitX", "AllOpHitY", "AllOpHitZ",
         "AllOpHitNFlash", "TPhotonSignal", "TPhotonX", "TPhotonY", "TPhotonZ"]
CATHODE_X = -300.0
UPSTREAM = ["no cathode photons", "photons, no signal OpHit", "OpHits, not in a flash",
            "flash with NHits < 3", "plane-0 flash >= 3 hits"]
PHOTON_BINS = np.array([1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100, 1000])


def per_event(truth: ak.Array, nmin: int) -> pd.DataFrame:
    rows, opdet_rows = [], []
    for ev in truth:
        tx, ty, tz, tsig = (np.asarray(ev[k]) for k in ("TPhotonX", "TPhotonY", "TPhotonZ", "TPhotonSignal"))
        cath = tx < CATHODE_X
        hx, hy, hz = (np.asarray(ev[k]) for k in ("AllOpHitX", "AllOpHitY", "AllOpHitZ"))
        hpe, hpur, hnf = np.asarray(ev.AllOpHitPE), np.asarray(ev.AllOpHitPur), np.asarray(ev.AllOpHitNFlash)
        hsig_c = (hpur > 0) & (hx < CATHODE_X)
        hit_pos = {}
        for x, y, z, pe in zip(hx[hsig_c], hy[hsig_c], hz[hsig_c], hpe[hsig_c]):
            key = (round(float(x)), round(float(y)), round(float(z)))
            hit_pos[key] = hit_pos.get(key, 0.0) + float(pe)
        for x, y, z, n in zip(tx[cath], ty[cath], tz[cath], tsig[cath]):
            if n > 0:
                key = (round(float(x)), round(float(y)), round(float(z)))
                opdet_rows.append((float(n), key in hit_pos, hit_pos.get(key, 0.0)))
        pl, pur, nh = np.asarray(ev.OpFlashPlane), np.asarray(ev.OpFlashPur), np.asarray(ev.OpFlashNHits)
        sig0 = (pl == 0) & (pur > 0)
        rows.append({
            "file": int(ev.file), "event": int(ev.Event), "flag": int(ev.Flag),
            "ph_cathode": float(tsig[cath].sum()), "ph_other": float(tsig[~cath].sum()),
            "n_opdet_ph_cathode": int((tsig[cath] > 0).sum()),
            "n_hit_cathode": int(hsig_c.sum()), "pe_hit_cathode": float(hpe[hsig_c].sum()),
            "n_hit_cathode_clustered": int((hsig_c & (hnf > 0)).sum()),
            "pe_hit_cathode_clustered": float(hpe[hsig_c & (hnf > 0)].sum()),
            "pe_hit_cathode_unclustered_max": float(hpe[hsig_c & (hnf == 0)].max()) if np.any(hsig_c & (hnf == 0)) else 0.0,
            "flash0_max_nhits": int(nh[sig0].max()) if sig0.any() else 0,
        })
    df = pd.DataFrame(rows)
    df["stage"] = np.select(
        [df.ph_cathode == 0, df.n_hit_cathode == 0, df.n_hit_cathode_clustered == 0, df.flash0_max_nhits < nmin],
        UPSTREAM[:4], UPSTREAM[4])
    return df, pd.DataFrame(opdet_rows, columns=["photons", "has_hit", "hit_pe"])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inputs", type=Path, default=A.DEFAULT_INPUTS)
    parser.add_argument("--out", type=Path, default=A.DATA / "upstream")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    truth, clus, cfg, t_drift = A.prepare(args.inputs, tuple(EXTRA))
    cat = A.classify(truth, clus, cfg, t_drift)
    cat["flag"] = ak.to_numpy(truth.Flag)
    up, opdet = per_event(truth, int(cfg["AdjOpFlashMinNHitCut"]))
    df = cat.merge(up, on=["file", "event", "flag"], validate="one_to_one")
    df["drift"] = A.anode_drift(df)
    d = df[df.has_cluster]
    df.to_csv(args.out / "anode_upstream_events.csv", index=False)

    lines = [f"clustered events: {len(d)}; of which drift < 100 cm: {int((d.drift < 100).sum())}"]
    lines.append("cascade on the cathode (fraction of clustered events), all / drift<100 / drift>500:")
    steps = {"signal photons on the cathode": d.ph_cathode > 0,
             "a cathode OpDet with a signal OpHit": d.n_hit_cathode > 0,
             "a signal cathode OpHit in a flash": d.n_hit_cathode_clustered > 0,
             "plane-0 signal flash with NHits >= 3": d.flash0_max_nhits >= int(cfg["AdjOpFlashMinNHitCut"]),
             "target flash (step 1)": d.target.astype(bool)}
    for k, m in steps.items():
        lines.append(f"  {k:40s} {m.mean():.3f} {m[d.drift < 100].mean():.3f} {m[d.drift > 500].mean():.3f}")
    lost = d[d.category.isin(["NHits/ratio", "membrane/end cap only", "no signal flash"])]
    lines.append(f"events lost before the ellipse (step-1 categories NHits/ratio, membrane only, none): {len(lost)} "
                 f"({len(lost) / len(d):.3f}); drift<100: {int((lost.drift < 100).sum())}")
    for c in ["NHits/ratio", "membrane/end cap only", "no signal flash"]:
        s = lost[lost.category == c]
        lines.append(f"  {c}: {len(s)} -> " + ", ".join(f"{k}: {v}" for k, v in s.stage.value_counts().items()))
    for lo, hi in [(0, 100), (100, 200), (200, 400), (400, 700)]:
        s = d[(d.drift >= lo) & (d.drift < hi)]
        lines.append(f"drift {lo}-{hi}: median signal photons on the cathode {s.ph_cathode.median():.0f} "
                     f"(on other planes {s.ph_other.median():.0f}); cathode OpDets with photons {s.n_opdet_ph_cathode.median():.0f}, "
                     f"with a signal hit {s.n_hit_cathode.median():.0f}; hit PE / photons "
                     f"{s.pe_hit_cathode.sum() / max(s.ph_cathode.sum(), 1):.2f}; clustered fraction of signal hit PE "
                     f"{s.pe_hit_cathode_clustered.sum() / max(s.pe_hit_cathode.sum(), 1):.3f}")
    idx = np.digitize(opdet.photons, PHOTON_BINS) - 1
    lines.append("P(signal OpHit | n signal photons on a cathode OpDet):")
    for i in range(len(PHOTON_BINS) - 1):
        m = idx == i
        if m.sum():
            lines.append(f"  {PHOTON_BINS[i]:4d}-{PHOTON_BINS[i + 1] - 1:4d} photons: {opdet.has_hit[m].mean():.3f} (n={int(m.sum())})")
    (args.out / "anode_upstream_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    centers = 0.5 * (A.DRIFT_BINS[1:] + A.DRIFT_BINS[:-1])
    with PdfPages(args.out / "anode_upstream.pdf") as pdf:
        fig, ax = plt.subplots(figsize=(8, 4.6))
        for color, (label, m) in zip(A.COLORS, steps.items()):
            frac, err, _ = A.binned_fraction(d.drift.to_numpy(), m.to_numpy(), A.DRIFT_BINS)
            ax.errorbar(centers, frac, yerr=err, color=color, lw=2, marker="o", ms=4, label=label)
        ax.set_xlabel("true drift distance [cm]")
        ax.set_ylabel("fraction of clustered events")
        ax.set_ylim(0, 1.02)
        ax.set_title("Cathode cascade: light, OpHits, flash, adjacency", fontsize=10)
        ax.legend(frameon=False, fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        fig.savefig(args.out / "cascade_vs_drift.pdf")
        pdf.savefig(fig)
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(7, 4.4))
        frac = [opdet.has_hit[idx == i].mean() for i in range(len(PHOTON_BINS) - 1)]
        err = [np.sqrt(f * (1 - f) / max((idx == i).sum(), 1)) for i, f in enumerate(frac)]
        x = np.sqrt(PHOTON_BINS[1:] * PHOTON_BINS[:-1])
        ax.errorbar(x, frac, yerr=err, color=A.COLORS[0], lw=2, marker="o", ms=4)
        ax.set_xscale("log")
        ax.set_xlabel("detected signal photons on a cathode OpDet")
        ax.set_ylabel("P(signal OpHit)")
        ax.set_ylim(0, 1.02)
        ax.set_title("OpHit-finder threshold (cathode OpDets)", fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        fig.savefig(args.out / "ophit_threshold.pdf")
        pdf.savefig(fig)
        plt.close(fig)


if __name__ == "__main__":
    main()
