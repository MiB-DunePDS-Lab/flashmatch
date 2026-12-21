"""Near-anode study, step 1b (reruns): flash-building parameters.

Each configuration is a SolarNuAna rerun of files 1-6 with one fcl override
(run_scan_gpvm.sh), compared with the nominal production of the same files.
For each: target coverage (nominal ellipse, with preselection), adjacent plane-0
signal flash with a 200 cm ellipse (no preselection), both overall and within
100 cm of the anode, plane-0 candidates per cluster, flashes per event, the
near-anode flash Y/Z resolution, the NHits of the best near-anode signal flash
and the clustered fraction of the cathode signal OpHit PE.

Usage (from the repository root, ~/CERN/env active):
    python studies/anode/anode_scan.py [--scan DIR] [--out DIR] [--points R:N ...]
--points adds, for each plane-0 ellipse radius R [cm] and NHits cut N, the adjacent plane-0
signal flash fraction (no preselection), overall and within 100 cm of the anode, and the
plane-0 candidates per cluster.
DIR holds one folder per configuration with anode_f01..06.root; "nominal" is
made of links to the production files.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import awkward as ak
import numpy as np
import pandas as pd

import anode_adjacency as A

CONFIGS = ["nominal", "rad150", "rad300", "rad1000", "mintime0p5", "mintime2p0",
           "maxtime0p8", "maxtime3p2", "nodup", "noweightedtime"]
LABELS = {"nominal": "nominal (Rad 600, MinTime 1.0, MaxTime 1.6, duplicates, weighted time)",
          "rad150": "OpFlashAlgoRad 150 cm", "rad300": "OpFlashAlgoRad 300 cm", "rad1000": "OpFlashAlgoRad 1000 cm",
          "mintime0p5": "OpFlashAlgoMinTime 0.5 us", "mintime2p0": "OpFlashAlgoMinTime 2.0 us",
          "maxtime0p8": "OpFlashAlgoMaxTime 0.8 us", "maxtime3p2": "OpFlashAlgoMaxTime 3.2 us",
          "nodup": "OpFlashAlgoHitDuplicates false", "noweightedtime": "OpFlashAlgoWeightedTime false"}
EXTRA = ["AllOpHitPE", "AllOpHitPur", "AllOpHitX", "AllOpHitNFlash"]


def half_width(r):
    return (np.percentile(r, 84) - np.percentile(r, 16)) / 2 if len(r) >= 10 else np.nan


def summarize(inputs: Path, points=()) -> dict:
    truth, clus, cfg, t_drift = A.prepare(inputs, tuple(EXTRA))
    extra = {}
    for r, nmin in points:
        s = A.classify(truth, clus, cfg, t_drift, semi_axis=r, min_nhit=nmin)
        s["drift"] = A.anode_drift(s)
        s = s[s.has_cluster]
        extra.update({f"adj{r}n{nmin}": s.adj_nhit_sig.mean(), f"adj{r}n{nmin}_d<100": s[s.drift < 100].adj_nhit_sig.mean(),
                      f"cand{r}n{nmin}": s.n_cand_plane0.mean()})
    nom = A.classify(truth, clus, cfg, t_drift)
    wide = A.classify(truth, clus, cfg, t_drift, semi_axis=200)
    for df in (nom, wide):
        df["drift"] = A.anode_drift(df)
    n, w = nom[nom.has_cluster], wide[wide.has_cluster]
    near = n[n.drift < 100]
    nb = near[near.best_pe.notna()]
    sig_c = (truth.AllOpHitPur > 0) & (truth.AllOpHitX < -300)
    pe_c = ak.sum(truth.AllOpHitPE[sig_c])
    pe_cc = ak.sum(truth.AllOpHitPE[sig_c & (truth.AllOpHitNFlash > 0)])
    return {
        "events": len(n),
        "target": n.target.mean(), "target_d<100": near.target.mean(),
        "adj200": w.adj_nhit_sig.mean(), "adj200_d<100": w[w.drift < 100].adj_nhit_sig.mean(),
        "cand100": n.n_cand_plane0.mean(), "cand200": w.n_cand_plane0.mean(),
        "flashes/event": float(ak.mean(ak.num(truth.OpFlashPE))),
        "plane0 flashes/event": float(ak.mean(ak.sum(truth.OpFlashPlane == 0, axis=1))),
        "Y res d<100": half_width((nb.best_y - nb.y_true).to_numpy()),
        "Z res d<100": half_width((nb.best_z - nb.z_true).to_numpy()),
        "best NHits d<100": nb.best_nhits.median(),
        "clustered PE frac": float(pe_cc / pe_c),
        "lost NHits": (n.category == "NHits/ratio").mean(), "lost ellipse": (n.category == "ellipse").mean(),
        **extra,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--scan", type=Path, default=A.DATA / "scan")
    parser.add_argument("--out", type=Path, default=A.DATA / "scan_results")
    parser.add_argument("--points", nargs="*", default=[], metavar="R:N",
                        help="extra adjacency points: plane-0 ellipse radius [cm] and NHits cut")
    args = parser.parse_args()
    points = [tuple(int(v) for v in p.split(":")) for p in args.points]
    args.out.mkdir(parents=True, exist_ok=True)
    nominal = args.scan / "nominal"
    nominal.mkdir(exist_ok=True)
    for i in range(1, 7):
        link = nominal / f"anode_f{i:02d}.root"
        if not link.exists():
            link.symlink_to(A.DEFAULT_INPUTS / f"anode_f{i:02d}.root")

    rows = {}
    for c in CONFIGS:
        if (args.scan / c).is_dir() and len(list((args.scan / c).glob("anode_f*.root"))) == 6:
            rows[LABELS[c]] = summarize(args.scan / c, points)
    table = pd.DataFrame(rows).T
    table.to_csv(args.out / "anode_scan.csv")
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.float_format", "{:.3f}".format):
        text = table.to_string()
    (args.out / "anode_scan_summary.txt").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
