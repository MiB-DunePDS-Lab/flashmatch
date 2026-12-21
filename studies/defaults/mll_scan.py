"""MLL defaults for SolarNuAna: lambda' efficiency of an offline scan, on all events.

LArSoft's FlashMatchBy "maximumlikelihood" keeps, among the candidate flashes of a cluster, the
one with the lowest NLL/n^2: lambda' here (nll_weighted of fm_maker). It needs no training, so
every event of the sample counts, not only the test split. Per configuration (run folder
SCAN/<name>/ with the fm_maker output) and per event:
  lambda'   the lowest-nll_weighted candidate has signal (label > 0)
  wrong     it has no signal
  none      the event has no candidate
  oracle    some candidate has signal
Events without candidates count as failures, as in fm_LightGBM.py. Configurations named
rRRR_nN (cathode radius RRR cm, NHits >= N) get the curves against the radius.

Output in OUT (default SCAN/mll_scan): mll_scan_summary.txt (values, paired bootstrap
differences to --ref, drift and energy bins), mll_scan.csv, mll_scan.pdf.

Usage (repo root, ~/CERN/env active):
    python studies/defaults/mll_scan.py SCAN [--ref r100_n6] [--out DIR] [--test-only]
--test-only keeps the test events of the truth split (split_key = truth), to compare with the
lambda' column of fm_LightGBM.py.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import ROOT
import uproot

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "studies" / "anode"))
import bkg_steps_plots as B  # noqa: E402

ANODE_X = 325.04
DRIFT_BINS = (0, 100, 200, 300, 400, 500, 650)
ENERGY_BINS = (0, 10, 15, 20, 25, 100)
OUTCOMES = ["oracle", "lambda", "wrong", "none"]
NAME = re.compile(r"r(\d+)_n(\d+)$")
NHIT_COLORS = {3: "#0072B2", 4: "#009E73", 5: "#E69F00", 6: "#D55E00"}


def load_events(run: Path) -> pd.DataFrame:
    """One row per event of the run: outcomes, candidates, drift and true energy."""
    path = next(run.glob("MLL_Features_*.root"))
    with uproot.open(path) as f:
        ev = f["event_tree"].arrays(["event_id", "x_true", "y_true", "z_true", "e_true"], library="pd")
        rows = f["feature_tree"].arrays(["event_id", "my_label", "nll_weighted"], library="pd")
    best = rows.loc[rows.groupby("event_id")["nll_weighted"].idxmin()].set_index("event_id")
    ev = ev.set_index("event_id").sort_index()
    ev["n_candidates"] = rows.groupby("event_id").size().reindex(ev.index, fill_value=0)
    label = best["my_label"].reindex(ev.index)
    ev["oracle"] = (rows.groupby("event_id")["my_label"].max().reindex(ev.index, fill_value=0) > 0).astype(float)
    ev["lambda"] = (label > 0).astype(float)
    ev["wrong"] = (label == 0).astype(float)
    ev["none"] = label.isna().astype(float)
    ev["drift"] = ANODE_X - ev["x_true"]
    return ev


def test_ids(ev: pd.DataFrame) -> np.ndarray:
    sys.path.insert(0, str(REPO))
    from fm_LightGBM import RANDOM_SEED, split_event_ids, truth_split_keys
    keys = truth_split_keys(ev.reset_index(), RANDOM_SEED)
    return split_event_ids(ev.index.to_numpy(), RANDOM_SEED, keys)[2]


def diff(a: pd.Series, b: pd.Series, idx) -> tuple[float, float]:
    d = b.to_numpy(float) - a.to_numpy(float)
    return d.mean(), d[idx].mean(axis=1).std()


def binned(lines, events, names, ref, rng, key, edges, title):
    lines += ["", f"{title}: lambda' efficiency, and the paired difference to {ref} [points]",
              f"{'config':10s} " + " ".join(f"{f'{lo}-{hi}':>13s}" for lo, hi in zip(edges[:-1], edges[1:]))]
    r = events[ref]
    sels = [((r[key] >= lo) & (r[key] < hi)).to_numpy() for lo, hi in zip(edges[:-1], edges[1:])]
    lines.append(f"{'events':10s} " + " ".join(f"{s.sum():13d}" for s in sels))
    for n in names:
        cells = []
        for s in sels:
            value = events[n]["lambda"][s].mean()
            if n == ref:
                cells.append(f"{value:13.3f}")
                continue
            m, e = diff(r["lambda"][s], events[n]["lambda"][s], rng.integers(0, s.sum(), size=(B.N_BOOTSTRAP, s.sum())))
            cells.append(f"{value:.3f} {100 * m:+.0f}+-{100 * e:.0f}")
        lines.append(f"{n:10s} " + " ".join(f"{c:>13s}" for c in cells))


def plot(events, names, ref, errors, path: Path):
    B.set_style()
    grid = {}
    for n in names:
        m = NAME.match(n)
        if m:
            grid.setdefault(int(m.group(2)), []).append((int(m.group(1)), n))
    canvas = ROOT.TCanvas("mll_scan", "", 1800, 600)
    canvas.Divide(3, 1, 0.002, 0.002)
    panels = [("lambda", "#lambda' efficiency"), ("wrong", "wrong-match fraction"), ("n_candidates", "candidates per event")]
    keep = []
    for ipad, (col, title) in enumerate(panels, start=1):
        pad = canvas.cd(ipad)
        pad.SetLeftMargin(0.17)
        ys = [events[n][col].mean() for n in names]
        lo, hi = min(ys), max(ys)
        span = hi - lo or 1.0
        frame = pad.DrawFrame(50, max(0.0, lo - 0.1 * span), 450, hi + 0.15 * span, f";cathode radius [cm];{title}")
        frame.GetXaxis().CenterTitle()
        frame.GetYaxis().CenterTitle()
        frame.GetYaxis().SetTitleOffset(1.35)
        leg = ROOT.TLegend(0.6, 0.18 if col != "n_candidates" else 0.7, 0.93, 0.42 if col != "n_candidates" else 0.93)
        leg.SetFillStyle(0)
        for nhit, points in sorted(grid.items()):
            points.sort()
            x = np.array([p[0] for p in points], dtype=float)
            y = np.array([events[p[1]][col].mean() for p in points])
            ey = np.array([errors.get((p[1], col), 0.0) for p in points])
            g = ROOT.TGraphErrors(len(points), x, y, np.zeros(len(points)), ey)
            color = ROOT.TColor.GetColor(NHIT_COLORS.get(nhit, "#555555"))
            g.SetLineColor(color)
            g.SetMarkerColor(color)
            g.SetMarkerStyle(20)
            g.SetMarkerSize(1.4)
            g.SetLineWidth(2)
            g.Draw("LP same")
            leg.AddEntry(g, f"NHits #geq {nhit}", "lp")
            keep.append(g)
        leg.Draw()
        keep += [frame, leg]
    B.save(canvas, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("scan", type=Path)
    parser.add_argument("--ref", default="r100_n6")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--test-only", action="store_true")
    args = parser.parse_args()
    out = args.out or args.scan / "mll_scan"
    out.mkdir(parents=True, exist_ok=True)

    names = sorted((d.name for d in args.scan.iterdir() if any(d.glob("MLL_Features_*.root"))),
                   key=lambda n: (int(NAME.match(n).group(2)), int(NAME.match(n).group(1))) if NAME.match(n) else (99, 0))
    events = {n: load_events(args.scan / n) for n in names}
    ref = events[args.ref]
    for n, ev in events.items():
        if not ev.index.equals(ref.index):
            raise ValueError(f"{n}: events differ from {args.ref}")
    if args.test_only:
        ids = test_ids(ref)
        events = {n: ev.loc[ev.index.isin(ids)] for n, ev in events.items()}
        ref = events[args.ref]
    rng = np.random.default_rng(B.BOOTSTRAP_SEED)
    idx = rng.integers(0, len(ref), size=(B.N_BOOTSTRAP, len(ref)))

    lines = [f"Scan {args.scan}: {len(ref)} events{' (test split)' if args.test_only else ''}",
             f"{'config':10s} {'cand.':>6s} " + " ".join(f"{c:>7s}" for c in OUTCOMES)]
    for n in names:
        ev = events[n]
        lines.append(f"{n:10s} {ev.n_candidates.mean():6.1f} " + " ".join(f"{ev[c].mean():7.3f}" for c in OUTCOMES))

    errors = {}
    lines += ["", f"Paired differences to {args.ref} [points], event bootstrap (68%)",
              f"{'config':10s} " + " ".join(f"{c:>12s}" for c in OUTCOMES)]
    for n in names:
        if n == args.ref:
            continue
        cells = []
        for c in OUTCOMES + ["n_candidates"]:
            m, e = diff(ref[c], events[n][c], idx)
            errors[(n, c)] = e
            if c != "n_candidates":
                cells.append(f"{100 * m:+.1f}+-{100 * e:.1f}")
        lines.append(f"{n:10s} " + " ".join(f"{c:>12s}" for c in cells))

    binned(lines, events, names, args.ref, rng, "drift", DRIFT_BINS, "drift bins [cm]")
    binned(lines, events, names, args.ref, rng, "e_true", ENERGY_BINS, "true-energy bins [MeV]")

    text = "\n".join(lines) + "\n"
    (out / "mll_scan_summary.txt").write_text(text)
    print(text)
    pd.DataFrame([{"config": n, "events": len(ev), "candidates": ev.n_candidates.mean(),
                   **{c: ev[c].mean() for c in OUTCOMES},
                   **{f"d_{c}": diff(ref[c], ev[c], idx)[0] for c in OUTCOMES},
                   **{f"e_{c}": errors.get((n, c), 0.0) for c in OUTCOMES}}
                  for n, ev in events.items()]).to_csv(out / "mll_scan.csv", index=False)
    plot(events, names, args.ref, errors, out / "mll_scan.pdf")


if __name__ == "__main__":
    main()
