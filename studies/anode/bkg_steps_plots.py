"""Matching efficiency versus drift, step by step (thesis-style figures, cf. eff_algo_comparison).

Scenarios, all on the events of the 200 cm production (11.7k events, same statistics):
  1. v10, NHits >= 6, 100 cm  runs/minhits6/with_bkg_3hits_matched (offline min_flash_nhits = 6)
  2. v10, NHits >= 3, 100 cm  runs/with_bkg_3hits_matched
  3. v11, NHits >= 3, 100 cm  runs/with_bkg_3hits_v11_matched
  4. v11, NHits >= 3, 200 cm  runs/with_bkg_3hits_v11_ellipses200
Efficiency = the method picks a flash with signal (label > 0) on the test events of each run,
Clopper-Pearson 68% intervals, as fm_LightGBM's he_eff_drift_* objects.
Writes, in OUT:
  eff_algo_<scenario>.pdf   the four methods for one scenario
  eff_steps_<method>.pdf    scenarios 1, 3, 4 for one method (2 and 3 coincide)
  eff_steps_summary.pdf     overall efficiency of each method versus scenario
  eff_steps_summary.txt

Usage (repo root, ~/CERN/env active):  python studies/anode/bkg_steps_plots.py
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import ROOT

RUNS = Path("/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM/anode/bkg_ellipse/runs")
OUT = RUNS.parent / "steps"
SCENARIOS = {
    "v10_nhit6": ("v10, NHits #geq 6, 100 cm", RUNS / "minhits6/with_bkg_3hits_matched"),
    "v10_nhit3": ("v10, NHits #geq 3, 100 cm", RUNS / "with_bkg_3hits_matched"),
    "v11_nhit3": ("v11, NHits #geq 3, 100 cm", RUNS / "with_bkg_3hits_v11_matched"),
    "v11_nhit3_200cm": ("v11, NHits #geq 3, 200 cm", RUNS / "with_bkg_3hits_v11_ellipses200"),
}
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
    set_style()
    OUT.mkdir(parents=True, exist_ok=True)
    events = {key: test_events(run) for key, (_, run) in SCENARIOS.items()}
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
               "candidates": ev["n_candidates"].mean()}
        for m, (name, _, col) in METHODS.items():
            k, n = int((ev[col] > 0).sum()), len(ev)
            row[m] = k / n
            row[m + "_lo"] = ROOT.TEfficiency.ClopperPearson(n, k, 0.683, False)
            row[m + "_hi"] = ROOT.TEfficiency.ClopperPearson(n, k, 0.683, True)
        rows.append(row)
    table = pd.DataFrame(rows)
    lines = [f"{'scenario':28s} {'events':>7s} {'cand.':>6s} " + " ".join(f"{m:>21s}" for m in METHODS)]
    for _, r in table.iterrows():
        lines.append(f"{r['scenario']:28s} {r['test events']:7d} {r['candidates']:6.1f} " + " ".join(
            f"{r[m]:.3f} [{r[m + '_lo']:.3f},{r[m + '_hi']:.3f}]" for m in METHODS))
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
