"""Matching efficiency versus drift, step by step (thesis-style figures, cf. eff_algo_comparison).

Scenarios, all on the events of the 200 cm production (11.7k events, same statistics):
  1. v10, NHits >= 6, 100 cm  RUNS/minhits6/with_bkg_3hits_matched (offline min_flash_nhits = 6)
  2. v10, NHits >= 3, 100 cm  RUNS/with_bkg_3hits_matched
  3. v11, NHits >= 3, 100 cm  RUNS/with_bkg_3hits_v11_matched
  4. v11, NHits >= 3, 200 cm  RUNS/with_bkg_3hits_v11_ellipses200
Efficiency = the method picks a flash with signal (label > 0) on the test events of each run,
Clopper-Pearson 68% intervals, as fm_LightGBM's he_eff_drift_* objects.
Writes, in OUT:
  eff_algo_<scenario>.pdf   the four methods for one scenario
  eff_steps_<method>.pdf    scenarios 1, 3, 4 for one method (2 and 3 coincide)
  eff_steps_summary.pdf     overall efficiency of each method versus scenario
  eff_steps_summary.txt     efficiencies, and the paired differences between scenarios on their
                            common test events (event bootstrap). With the split_key = truth runs
                            the test events are the same in every scenario. The classifier working
                            points are averaged over the run and its retrainings in
                            RUNS/seeds/<run>/f1.0_s*/ (bkg_learning_curve.sh), if present.

Usage (repo root, ~/CERN/env active):  python studies/anode/bkg_steps_plots.py [--runs DIR] [--out DIR]
"""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import ROOT

BKG = Path("/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM/anode/bkg_ellipse")
SCENARIOS = {
    "v10_nhit6": ("v10, NHits #geq 6, 100 cm", "minhits6/with_bkg_3hits_matched"),
    "v10_nhit3": ("v10, NHits #geq 3, 100 cm", "with_bkg_3hits_matched"),
    "v11_nhit3": ("v11, NHits #geq 3, 100 cm", "with_bkg_3hits_v11_matched"),
    "v11_nhit3_200cm": ("v11, NHits #geq 3, 200 cm", "with_bkg_3hits_v11_ellipses200"),
}
STEPS = [("v10_nhit6", "v10_nhit3"), ("v10_nhit3", "v11_nhit3"), ("v11_nhit3", "v11_nhit3_200cm"),
         ("v10_nhit6", "v11_nhit3_200cm")]
WORKING_POINTS = [0.90, 0.95, 0.99]
N_BOOTSTRAP = 2000
BOOTSTRAP_SEED = 12345
METHODS = {"oracle": ("Oracle", "#000000", "oracle_any"),
           "model": ("GBDT", "#D55E00", "model_any"),
           "nll": ("#lambda'(f,c)", "#56B4E9", "nll_any"),
           "maxpe": ("Default", "#E69F00", "maxpe_any")}
SCENARIO_COLORS = {"v10_nhit6": "#999999", "v11_nhit3": "#0072B2", "v11_nhit3_200cm": "#D55E00"}
SCENARIO_MARKERS = {"v10_nhit6": 21, "v11_nhit3": 20, "v11_nhit3_200cm": 33}
SUMMARY_LABELS = ["#splitline{v10, NHits #geq 6}{100 cm}", "#splitline{v10, NHits #geq 3}{100 cm}",
                  "#splitline{v11, NHits #geq 3}{100 cm}", "#splitline{v11, NHits #geq 3}{200 cm}"]
N_BINS, DRIFT_MAX, Y_MAX = 13, 650.0, 1.45


def set_style():
    ROOT.gROOT.SetBatch(True)
    s = ROOT.gStyle
    s.SetOptStat(0)
    s.SetOptTitle(0)
    s.SetTextFont(132)
    s.SetLegendFont(132)
    s.SetLabelFont(132, "XYZ")
    s.SetTitleFont(132, "XYZ")
    s.SetLabelSize(0.05, "XYZ")
    s.SetTitleSize(0.06, "XYZ")
    s.SetTitleOffset(1.05, "X")
    s.SetTitleOffset(1.15, "Y")
    s.SetPadLeftMargin(0.14)
    s.SetPadBottomMargin(0.14)
    s.SetPadRightMargin(0.04)
    s.SetPadTopMargin(0.05)
    s.SetPadTickX(1)
    s.SetPadTickY(1)
    s.SetEndErrorSize(0)
    s.SetLegendBorderSize(0)
    s.SetLegendFillColor(0)


def save(canvas: ROOT.TCanvas, path: Path):
    canvas.SaveAs(str(path))
    subprocess.run(["pdfcrop", "--margins", "4", str(path), str(path)], check=True, capture_output=True)


def test_events(run: Path) -> pd.DataFrame:
    files = list(run.glob("MLL_LightGBM_*_test_events.csv"))
    if len(files) != 1:
        raise FileNotFoundError(f"{run}: expected one LightGBM test_events.csv, found {files}")
    return pd.read_csv(files[0])


def classifier_good(run: Path) -> pd.DataFrame:
    """Per test event: accepted and correct at each classifier working point (definition any)."""
    mq = pd.read_csv(next(run.glob("MLL_MatchQuality_*_test_events.csv")))
    wp = pd.read_csv(next(run.glob("MLL_MatchQuality_*_working_points.csv")))
    wp = wp[(wp.definition == "any") & (wp.method == "classifier")]
    out = pd.DataFrame({"event_id": mq.event_id})
    has = mq.n_candidates.to_numpy() > 0
    for target in WORKING_POINTS:
        thr = float(wp.loc[np.isclose(wp.purity_target.astype(float), target), "threshold"].iloc[0])
        out[f"clf{int(round(target * 100))}"] = (has & (mq.p_any.to_numpy() >= thr) & (mq.correct_any.to_numpy() == 1))
    return out


def scenario_events(run: Path) -> tuple[pd.DataFrame, list[pd.DataFrame]]:
    """Test events of a run with the per-event outcomes, classifier columns averaged over seeds,
    and the classifier outcomes of each seed."""
    ev = test_events(run)
    ev["key"] = list(zip(ev.e_true.round(3), ev.x_true.round(2)))
    seeds = [run] + sorted((RUNS / "seeds" / run.relative_to(RUNS)).glob("f1.0_s*"))
    clf = [classifier_good(d).set_index("event_id").astype(float) for d in seeds
           if any(d.glob("MLL_MatchQuality_*_test_events.csv"))]
    per_seed = [ev[["event_id", "key"]].join(c, on="event_id") for c in clf]
    return ev.join(sum(clf) / len(clf), on="event_id"), per_seed


def seed_spread(seeds: dict, rng) -> list[str]:
    """Spread of the paired classifier differences over the training seeds (seed i of a with seed i of b)."""
    cols = [f"clf{int(round(t * 100))}" for t in WORKING_POINTS]
    lines = ["", "Classifier differences per training seed (b - a); sd over seeds, and sd/sqrt(n) of their mean",
             f"{'a -> b':40s} " + " ".join(f"{c:>30s}" for c in cols)]
    for a, b in STEPS:
        n = min(len(seeds[a]), len(seeds[b]))
        cells = []
        for c in cols:
            d = np.array([seeds[a][i].merge(seeds[b][i], on="key", suffixes=("_a", "_b")).eval(f"{c}_b - {c}_a").mean()
                          for i in range(n)])
            cells.append(" ".join(f"{x:+.3f}" for x in d) + f" sd {d.std(ddof=1):.3f}/{d.std(ddof=1) / np.sqrt(n):.3f}")
        lines.append(f"{a + ' -> ' + b:40s} " + " ".join(f"{x:>30s}" for x in cells))
    return lines


def paired_by_drift(events: dict, a: str, b: str, rng, bins=(0, 100, 200, 300, 400, 500, 650)) -> list[str]:
    cols = ["oracle_any", "model_any", "nll_any", "maxpe_any", "clf90", "clf95", "clf99"]
    m = events[a].merge(events[b], on="key", suffixes=("_a", "_b"))
    lines = ["", f"Paired differences {a} -> {b} in drift bins [cm] (event bootstrap, 68%)",
             f"{'drift':>10s} {'events':>7s} " + " ".join(f"{c:>15s}" for c in cols)]
    for lo, hi in zip(bins[:-1], bins[1:]):
        s = m[(m.drift_a >= lo) & (m.drift_a < hi)]
        idx = rng.integers(0, len(s), size=(N_BOOTSTRAP, len(s)))
        cells = []
        for c in cols:
            d = s[c + "_b"].to_numpy(float) - s[c + "_a"].to_numpy(float)
            cells.append(f"{d.mean():+.3f}+-{d[idx].mean(axis=1).std():.3f}")
        lines.append(f"{f'{lo}-{hi}':>10s} {len(s):7d} " + " ".join(f"{x:>15s}" for x in cells))
    return lines


def paired_differences(events: dict, rng) -> list[str]:
    cols = [c for _, _, c in METHODS.values()] + [f"clf{int(round(t * 100))}" for t in WORKING_POINTS]
    lines = ["", "Paired differences (b - a) on the common test events; +- = event bootstrap (68%)",
             f"{'a -> b':40s} {'events':>7s} " + " ".join(f"{c:>16s}" for c in cols)]
    for a, b in STEPS:
        m = events[a].merge(events[b], on="key", suffixes=("_a", "_b"))
        idx = rng.integers(0, len(m), size=(N_BOOTSTRAP, len(m)))
        cells = []
        for c in cols:
            d = m[c + "_b"].to_numpy(float) - m[c + "_a"].to_numpy(float)
            cells.append(f"{d.mean():+.4f}+-{d[idx].mean(axis=1).std():.4f}")
        lines.append(f"{a + ' -> ' + b:40s} {len(m):7d} " + " ".join(f"{x:>16s}" for x in cells))
    return lines


def efficiency(name: str, ev: pd.DataFrame, column: str, color: str, marker: int) -> ROOT.TEfficiency:
    eff = ROOT.TEfficiency(name, ";Drift [cm];Matching Efficiency", N_BINS, 0.0, DRIFT_MAX)
    for passed, drift in zip(ev[column].to_numpy() > 0, ev["drift"].to_numpy()):
        eff.Fill(bool(passed), float(min(drift, DRIFT_MAX - 1e-3)))
    eff.SetStatisticOption(ROOT.TEfficiency.kFCP)
    eff.SetConfidenceLevel(0.683)
    c = ROOT.TColor.GetColor(color)
    eff.SetLineColor(c)
    eff.SetMarkerColor(c)
    eff.SetMarkerStyle(marker)
    eff.SetMarkerSize(1.0)
    eff.SetLineWidth(2)
    return eff


def draw(effs: list[tuple[ROOT.TEfficiency, str]], path: Path, header: str | None = None):
    canvas = ROOT.TCanvas(path.stem, "", 800, 600)
    frame = canvas.DrawFrame(0.0, 0.0, DRIFT_MAX, Y_MAX, ";Drift [cm];Matching Efficiency")
    frame.GetXaxis().SetNdivisions(507)
    frame.GetXaxis().CenterTitle()
    frame.GetYaxis().CenterTitle()
    legend = ROOT.TLegend(0.17, 0.75, 0.94, 0.94)
    legend.SetNColumns(2)
    legend.SetFillStyle(0)
    legend.SetTextSize(0.042)
    if header:
        legend.SetHeader(header)
    for eff, label in effs:
        eff.Draw("P same")
        legend.AddEntry(eff, label, "p")
    legend.Draw()
    save(canvas, path)
    canvas.Close()


def main():
    global RUNS
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--runs", type=Path, default=BKG / "runs")
    parser.add_argument("--out", type=Path, default=BKG / "steps")
    args = parser.parse_args()
    RUNS, OUT = args.runs, args.out
    set_style()
    OUT.mkdir(parents=True, exist_ok=True)
    loaded = {key: scenario_events(RUNS / sub) for key, (_, sub) in SCENARIOS.items()}
    events = {key: ev for key, (ev, _) in loaded.items()}
    seeds = {key: per_seed for key, (_, per_seed) in loaded.items()}
    keep = []

    for key, (label, _) in SCENARIOS.items():
        effs = [(efficiency(f"e_{key}_{m}", events[key], col, color, 21), name)
                for m, (name, color, col) in METHODS.items()]
        keep += effs
        draw(effs, OUT / f"eff_algo_{key}.pdf", label)

    for m, (name, _, col) in METHODS.items():
        effs = [(efficiency(f"s_{m}_{key}", events[key], col, color, SCENARIO_MARKERS[key]), SCENARIOS[key][0])
                for key, color in SCENARIO_COLORS.items()]
        keep += effs
        draw(effs, OUT / f"eff_steps_{m}.pdf", name)

    rows = []
    for key, (label, _) in SCENARIOS.items():
        ev = events[key]
        row = {"scenario": label.replace("#geq", ">="), "test events": len(ev),
               "candidates": ev["n_candidates"].mean(), "seeds": len(seeds[key])}
        for t in WORKING_POINTS:
            row[f"clf{int(round(t * 100))}"] = ev[f"clf{int(round(t * 100))}"].mean()
        for m, (name, _, col) in METHODS.items():
            k, n = int((ev[col] > 0).sum()), len(ev)
            row[m] = k / n
            row[m + "_lo"] = ROOT.TEfficiency.ClopperPearson(n, k, 0.683, False)
            row[m + "_hi"] = ROOT.TEfficiency.ClopperPearson(n, k, 0.683, True)
        rows.append(row)
    table = pd.DataFrame(rows)
    clf_cols = [f"clf{int(round(t * 100))}" for t in WORKING_POINTS]
    lines = [f"{'scenario':28s} {'events':>7s} {'cand.':>6s} " + " ".join(f"{m:>21s}" for m in METHODS)
             + " " + " ".join(f"{c:>6s}" for c in clf_cols) + "  seeds"]
    for _, r in table.iterrows():
        lines.append(f"{r['scenario']:28s} {r['test events']:7d} {r['candidates']:6.1f} " + " ".join(
            f"{r[m]:.3f} [{r[m + '_lo']:.3f},{r[m + '_hi']:.3f}]" for m in METHODS)
            + " " + " ".join(f"{r[c]:6.3f}" for c in clf_cols) + f"  {r['seeds']:5d}")
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    lines += paired_differences(events, rng)
    lines += seed_spread(seeds, rng)
    lines += paired_by_drift(events, "v11_nhit3", "v11_nhit3_200cm", rng)
    text = "\n".join(lines) + "\n"
    (OUT / "eff_steps_summary.txt").write_text(text)
    print(text)

    canvas = ROOT.TCanvas("summary", "", 800, 600)
    canvas.SetBottomMargin(0.2)
    n = len(SCENARIOS)
    frame = canvas.DrawFrame(0.5, 0.0, n + 0.5, Y_MAX, ";;Matching Efficiency")
    frame.GetXaxis().SetNdivisions(n, False)
    frame.GetXaxis().SetLabelSize(0)
    frame.GetYaxis().CenterTitle()
    labels = []
    for i, label in enumerate(SUMMARY_LABELS):
        t = ROOT.TLatex(i + 1, -0.04, label)
        t.SetTextAlign(23)
        t.SetTextFont(132)
        t.SetTextSize(0.04)
        t.Draw()
        labels.append(t)
    legend = ROOT.TLegend(0.17, 0.8, 0.94, 0.94)
    legend.SetNColumns(2)
    legend.SetFillStyle(0)
    legend.SetTextSize(0.042)
    graphs = []
    for m, (name, color, _) in METHODS.items():
        x = np.arange(1, n + 1, dtype=float)
        y = table[m].to_numpy(float)
        g = ROOT.TGraphAsymmErrors(n, x, y, np.zeros(n), np.zeros(n),
                                   y - table[m + "_lo"].to_numpy(float), table[m + "_hi"].to_numpy(float) - y)
        c = ROOT.TColor.GetColor(color)
        g.SetLineColor(c)
        g.SetMarkerColor(c)
        g.SetMarkerStyle(21)
        g.SetLineWidth(2)
        g.Draw("LP same")
        legend.AddEntry(g, name, "lp")
        graphs.append(g)
    legend.Draw()
    save(canvas, OUT / "eff_steps_summary.pdf")


if __name__ == "__main__":
    main()
