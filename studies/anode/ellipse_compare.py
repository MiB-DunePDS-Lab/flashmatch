"""Near-anode study, step 4: offline ellipse configurations compared on the same test events.

All configurations of a scan (ellipse_scan.sh) come from one production and the same
truth-key split, so their test events are identical and the comparison is paired on
event_id. For every method (Oracle, GBDT, lambda', Default = max PE, and the classifier at
90/95/99% purity, averaged over the run and its retrainings in SCAN/seeds/<name>/f1.0_s*):
  - efficiency on the test events (label > 0), candidates per event, classifier AUC;
  - paired difference to the reference configuration (event bootstrap, 68%), and for the
    classifier the error of the seed mean;
  - the same in 100 cm drift bins;
and a figure of efficiency against candidates per event, one panel per method, with the
fixed and the drift-dependent configurations as two families. Error bars: paired error of
the difference to the reference.

Usage (repo root, ~/CERN/env active):
    python studies/anode/ellipse_compare.py SCAN_DIR [--ref fixed200] [--out DIR]
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
import ROOT

import bkg_steps_plots as B

COLUMNS = {"oracle_any": "Oracle", "model_any": "GBDT", "nll_any": "#lambda'(f,c)", "maxpe_any": "Default",
           "clf90": "classifier, 90% purity", "clf95": "classifier, 95% purity", "clf99": "classifier, 99% purity"}
PANELS = ["oracle_any", "model_any", "nll_any", "maxpe_any", "clf95", "clf99"]
FAMILY_COLORS = {"fixed": "#0072B2", "drift": "#D55E00", "other": "#555555"}
MARKERS = (21, 22, 23, 33, 34, 29, 25, 26, 32, 27, 28, 24, 30, 46, 47)
DRIFT_BINS = (0, 100, 200, 300, 400, 500, 650)
CATHODE = re.compile(r"r(\d+)_n(\d+)$")  # studies/defaults: cathode radius, NHits cut; NHits >= 3 is the fixed curve


def family(name: str) -> str:
    m = CATHODE.match(name)
    if m:
        return "fixed" if m.group(2) == "3" else "other"
    if name.startswith("fixed") and "_m" not in name:
        return "fixed"
    return "drift" if name.startswith(("lin", "opt")) else "other"


def label(name: str) -> str:
    m = CATHODE.match(name)
    if m:
        return f"{m.group(1)} cm" + (f", NHits #geq {m.group(2)}" if m.group(2) != "3" else "")
    base, _, scale = name.partition("_x")
    if scale:
        return f"{label(base)} #times{scale}"
    if name.startswith("fixed"):
        r, _, m = name[5:].partition("_m")
        return f"{r} cm" + (f", walls {m}" if m else "")
    head, _, tail = name.partition("_")
    if tail.startswith("b"):
        return f"{'opt.' if head.startswith('opt') else 'lin.'}, bkg of fixed {tail[1:]}"
    return f"linear {head[3:]}#rightarrow{tail}"


def config_events(scan: Path, name: str):
    """Test events of a configuration with the classifier averaged over seeds, the per-seed
    classifier outcomes and the per-seed AUC."""
    run = scan / name
    ev = B.test_events(run).set_index("event_id").sort_index()
    dirs = [d for d in [run] + sorted((scan / "seeds" / name).glob("f1.0_s*"))
            if any(d.glob("MLL_MatchQuality_*_test_events.csv"))]
    clf = [B.classifier_good(d).set_index("event_id").astype(float) for d in dirs]
    auc = [float(pd.read_csv(next(d.glob("MLL_MatchQuality_*_working_points.csv"))).test_auc.iloc[0]) for d in dirs]
    return ev.join(sum(clf) / len(clf)), clf, auc


def bootstrap_diff(a: pd.Series, b: pd.Series, idx) -> tuple[float, float]:
    d = b.to_numpy(float) - a.to_numpy(float)
    return d.mean(), d[idx].mean(axis=1).std()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("scan", type=Path)
    parser.add_argument("--ref", default="fixed200")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    out = args.out or args.scan / "compare"
    out.mkdir(parents=True, exist_ok=True)
    B.set_style()

    names = sorted((d.name for d in args.scan.iterdir() if any(d.glob("MLL_LightGBM_*_test_events.csv"))),
                   key=lambda n: (family(n), n))
    loaded = {n: config_events(args.scan, n) for n in names}
    events = {n: v[0] for n, v in loaded.items()}
    ref = events[args.ref]
    for n, ev in events.items():
        if not ev.index.equals(ref.index):
            raise ValueError(f"{n}: test events differ from {args.ref}")
    rng = np.random.default_rng(B.BOOTSTRAP_SEED)
    idx = rng.integers(0, len(ref), size=(B.N_BOOTSTRAP, len(ref)))
    cols = list(COLUMNS)

    lines = [f"Scan {args.scan}: {len(ref)} common test events; classifier = mean of the seeds; AUC of the classifier",
             f"{'config':16s} {'seeds':>5s} {'cand.':>6s} " + " ".join(f"{c:>10s}" for c in cols) + f" {'AUC':>6s}"]
    for n in names:
        ev, _, auc = loaded[n]
        lines.append(f"{n:16s} {len(auc):5d} {ev.n_candidates.mean():6.1f} "
                     + " ".join(f"{(ev[c] > 0).mean() if c.endswith('_any') else ev[c].mean():10.3f}" for c in cols)
                     + f" {np.mean(auc):6.3f}")

    lines += ["", f"Paired differences to {args.ref} [points]: event bootstrap (68%); classifier also +- error of the seed mean",
              f"{'config':16s} " + " ".join(f"{c:>17s}" for c in cols)]
    diffs = {}
    for n in names:
        if n == args.ref:
            continue
        cells = []
        for c in cols:
            a = (ref[c] > 0) if c.endswith("_any") else ref[c]
            b = (events[n][c] > 0) if c.endswith("_any") else events[n][c]
            mean, err = bootstrap_diff(a, b, idx)
            diffs[(n, c)] = (mean, err)
            cell = f"{100 * mean:+.1f}+-{100 * err:.1f}"
            if c.startswith("clf"):
                clf_a, clf_b = loaded[args.ref][1], loaded[n][1]
                k = min(len(clf_a), len(clf_b))
                per_seed = np.array([(clf_b[i][c] - clf_a[i][c]).mean() for i in range(k)])
                cell += f"+-{100 * per_seed.std(ddof=1) / np.sqrt(k):.1f}" if k > 1 else ""
            cells.append(cell)
        lines.append(f"{n:16s} " + " ".join(f"{x:>17s}" for x in cells))

    for n in names:
        if n == args.ref:
            continue
        lines += ["", f"{args.ref} -> {n} in drift bins [cm], points (event bootstrap, 68%)",
                  f"{'drift':>8s} {'events':>6s} " + " ".join(f"{c:>12s}" for c in cols)]
        for lo, hi in zip(DRIFT_BINS[:-1], DRIFT_BINS[1:]):
            sel = ((ref.drift >= lo) & (ref.drift < hi)).to_numpy()
            sidx = rng.integers(0, sel.sum(), size=(B.N_BOOTSTRAP, sel.sum()))
            cells = []
            for c in cols:
                a = ((ref[c] > 0) if c.endswith("_any") else ref[c])[sel]
                b = ((events[n][c] > 0) if c.endswith("_any") else events[n][c])[sel]
                mean, err = bootstrap_diff(a, b, sidx)
                cells.append(f"{100 * mean:+.0f}+-{100 * err:.0f}")
            lines.append(f"{f'{lo}-{hi}':>8s} {sel.sum():6d} " + " ".join(f"{x:>12s}" for x in cells))

    text = "\n".join(lines) + "\n"
    (out / "ellipse_compare_summary.txt").write_text(text)
    print(text)

    canvas = ROOT.TCanvas("ellipse_compare", "", 1800, 900)
    panels = ROOT.TPad("panels", "", 0.0, 0.0, 0.8, 1.0)
    side = ROOT.TPad("side", "", 0.8, 0.0, 1.0, 1.0)
    for p in (panels, side):
        p.Draw()
    panels.Divide(3, 2, 0.002, 0.002)
    markers = {n: 20 for n in names if family(n) == "fixed"}
    markers.update({n: m for n, m in zip([n for n in names if family(n) != "fixed"], MARKERS)})
    keep, legend = [], {}
    for ipad, c in enumerate(PANELS, start=1):
        pad = panels.cd(ipad)
        pad.SetLeftMargin(0.17)
        pad.SetBottomMargin(0.16)
        x = {n: events[n].n_candidates.mean() for n in names}
        y = {n: ((events[n][c] > 0) if c.endswith("_any") else events[n][c]).mean() for n in names}
        e = {n: diffs.get((n, c), (0.0, 0.0))[1] for n in names}
        lo, hi = min(y.values()) - 0.03, max(y.values()) + 0.03
        frame = pad.DrawFrame(0.0, lo, 1.2 * max(x.values()), hi, f";candidates per event;{COLUMNS[c]}")
        for axis in (frame.GetXaxis(), frame.GetYaxis()):
            axis.CenterTitle()
            axis.SetLabelSize(0.06)
            axis.SetTitleSize(0.065)
        frame.GetYaxis().SetTitleOffset(1.3)
        frame.GetXaxis().SetNdivisions(505)
        fixed = sorted((n for n in names if family(n) == "fixed"), key=lambda n: x[n])
        groups = [fixed] + [[n] for n in names if family(n) != "fixed"]
        for members in filter(None, groups):
            g = ROOT.TGraphErrors(len(members), np.array([x[n] for n in members]), np.array([y[n] for n in members]),
                                  np.zeros(len(members)), np.array([e[n] for n in members]))
            col = ROOT.TColor.GetColor(FAMILY_COLORS[family(members[0])])
            g.SetLineColor(col)
            g.SetMarkerColor(col)
            g.SetMarkerStyle(markers[members[0]])
            g.SetMarkerSize(1.9)
            g.SetLineWidth(2)
            g.Draw("LP same" if members is fixed else "P same")
            keep.append(g)
            legend.setdefault(members[0], g)
        rising = len(fixed) < 2 or y[fixed[-1]] >= y[fixed[0]]
        for n in fixed:
            t = ROOT.TLatex(x[n], y[n], f"{label(n).split()[0]}  " if rising else f"  {label(n).split()[0]}")
            t.SetTextFont(132)
            t.SetTextSize(0.055)
            t.SetTextColor(ROOT.TColor.GetColor(FAMILY_COLORS["fixed"]))
            t.SetTextAlign(32 if rising else 12)
            t.Draw()
            keep.append(t)
        keep.append(frame)
    side.cd()
    leg = ROOT.TLegend(0.02, 0.25, 0.98, 0.9)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextFont(132)
    leg.SetTextSize(0.075)
    for n, g in legend.items():
        leg.AddEntry(g, "fixed, r [cm]" if family(n) == "fixed" else label(n), "lp" if family(n) == "fixed" else "p")
    leg.Draw()
    B.save(canvas, out / "ellipse_compare.pdf")


if __name__ == "__main__":
    main()
