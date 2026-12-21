"""Near-anode study, step 1b (offline part): the flash Y/Z centroid estimator.

AdjOpHitsUtils::MakeFlashVector sets the flash Y, Z to the PE-weighted mean
position of the flash OpHits with PE >= OpFlashAlgoHotVertexThld x the largest
hit PE (0.3).  SaveSignalOpHits stores every (flash, OpHit) pair with the OpDet
position and PE, so the centroid can be recomputed with other thresholds and
weights.  The nominal estimator must reproduce the stored OpFlashY/Z.

For each estimator: Y/Z resolution of the largest-signal-PE plane-0 flash vs the
true drift distance, and the adjacent plane-0 signal flash fraction (NHits >= 3,
no preselection) for the nominal 100 cm and a 200 cm ellipse, with the number of
plane-0 candidates per cluster.

Usage (from the repository root, ~/CERN/env active):
    python studies/anode/anode_centroid.py [--inputs DIR] [--out DIR] [--points R:N ...]
--points adds the adjacent fraction and candidates for each plane-0 ellipse radius R [cm]
and NHits cut N.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import awkward as ak
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

import anode_adjacency as A  # noqa: E402

PAIRS = ["OpHitFlashID", "OpHitPE", "OpHitY", "OpHitZ"]
ESTIMATORS = {  # name: (hit threshold relative to the largest hit PE, PE weight power)
    "nominal (>= 0.3 max, PE)": (0.3, 1),
    "all hits, PE": (0.0, 1),
    ">= 0.5 max, PE": (0.5, 1),
    ">= 0.8 max, PE": (0.8, 1),
    "largest hit only": (1.0, 1),
    "all hits, PE^2": (0.0, 2),
}
RES_BINS = np.array([0, 100, 200, 300, 400, 500, 700])


def centroids(truth: ak.Array, thr: float, power: int):
    """Recomputed OpFlashY, OpFlashZ (jagged like OpFlashPE)."""
    ys, zs = [], []
    for ev in truth:
        fid = np.asarray(ev.OpHitFlashID).astype(int)
        pe, y, z = np.asarray(ev.OpHitPE), np.asarray(ev.OpHitY), np.asarray(ev.OpHitZ)
        ey, ez = [], []
        for i in range(len(ev.OpFlashPE)):
            m = fid == i
            p = pe[m]
            keep = p >= thr * p.max() - 1e-6
            w = p[keep] ** power
            ey.append(float(np.sum(y[m][keep] * w) / np.sum(w)))
            ez.append(float(np.sum(z[m][keep] * w) / np.sum(w)))
        ys.append(ey)
        zs.append(ez)
    return ak.Array(ys), ak.Array(zs)


def half_width(r):
    return (np.percentile(r, 84) - np.percentile(r, 16)) / 2 if len(r) >= 10 else np.nan


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inputs", type=Path, default=A.DEFAULT_INPUTS)
    parser.add_argument("--out", type=Path, default=A.DATA / "centroid")
    parser.add_argument("--points", nargs="*", default=[], metavar="R:N",
                        help="extra adjacency points: plane-0 ellipse radius [cm] and NHits cut")
    args = parser.parse_args()
    points = [tuple(int(v) for v in p.split(":")) for p in args.points]
    args.out.mkdir(parents=True, exist_ok=True)

    truth, clus, cfg, t_drift = A.prepare(args.inputs, tuple(PAIRS))
    lines = [f"inputs: {args.inputs}; HotVertexThld in the files: {cfg['OpFlashAlgoHotVertexThld']:.2f}"]
    results = {}
    for name, (thr, power) in ESTIMATORS.items():
        ny, nz = centroids(truth, thr, power)
        if name.startswith("nominal"):
            dev = max(float(ak.max(abs(ak.flatten(ny - truth.OpFlashY)))),
                      float(ak.max(abs(ak.flatten(nz - truth.OpFlashZ)))))
            lines.append(f"nominal estimator vs stored OpFlashY/Z: max |difference| = {dev:.3g} cm")
        t = ak.with_field(ak.with_field(truth, ny, "OpFlashY"), nz, "OpFlashZ")
        res = {}
        for r, nmin in [(None, None), (200, None)] + points:
            df = A.classify(t, clus, cfg, t_drift, semi_axis=r, min_nhit=nmin)
            df = df[df.has_cluster].copy()
            df["drift"] = A.anode_drift(df)
            res[(r, nmin)] = df
        df = res[(None, None)]
        d = df[df.best_pe.notna()]
        idx = np.digitize(d.drift, RES_BINS) - 1
        wy = [half_width((d.best_y - d.y_true)[idx == i].to_numpy()) for i in range(len(RES_BINS) - 1)]
        wz = [half_width((d.best_z - d.z_true)[idx == i].to_numpy()) for i in range(len(RES_BINS) - 1)]
        cov = {r: (res[r].adj_nhit_sig.mean(), res[r][res[r].drift < 100].adj_nhit_sig.mean(),
                   res[r].n_cand_plane0.mean()) for r in res}
        results[name] = (wy, wz, cov)
        lines.append(f"{name:26s} flash Y/Z half-width [cm] by drift bin {RES_BINS.tolist()}: "
                     + " ".join(f"{a:.0f}/{b:.0f}" for a, b in zip(wy, wz)))
        for (r, nmin), (c_all, c_an, n_c) in cov.items():
            cut = f", NHits >= {nmin}" if nmin else ""
            lines.append(f"{'':26s} ellipse {r or 100:3d} cm{cut}: adjacent signal flash {c_all:.3f}, drift<100 {c_an:.3f}, "
                         f"plane-0 candidates/cluster {n_c:.2f}")

    (args.out / "anode_centroid_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    centers = 0.5 * (RES_BINS[1:] + RES_BINS[:-1])
    with PdfPages(args.out / "anode_centroid.pdf") as pdf:
        fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True)
        for color, (name, (wy, wz, _)) in zip(A.COLORS, results.items()):
            axes[0].plot(centers, wy, color=color, lw=2, marker="o", ms=4, label=name)
            axes[1].plot(centers, wz, color=color, lw=2, marker="o", ms=4, label=name)
        for ax, c in zip(axes, "YZ"):
            ax.set_xlabel("true drift distance [cm]")
            ax.set_title(f"flash {c} resolution (16-84% half-width)", fontsize=10)
            ax.spines[["top", "right"]].set_visible(False)
        axes[0].set_ylabel("cm")
        axes[0].legend(frameon=False, fontsize=7)
        fig.tight_layout()
        fig.savefig(args.out / "centroid_resolution.pdf")
        pdf.savefig(fig)
        plt.close(fig)


if __name__ == "__main__":
    main()
