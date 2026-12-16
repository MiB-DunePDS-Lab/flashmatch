"""Near-anode study, step 3: 100 cm vs 200 cm adjacency ellipse on the background sample.

Full offline chain (studies/nhit/nhit_chain.sh) in RUNS/<sample>/ for
  with_bkg_3hits_v11              100 cm, full statistics
  with_bkg_3hits_v11_matched      100 cm, events of the 200 cm production (bkg_matched_subset.py)
  with_bkg_3hits_v11_ellipses200  200 cm
Writes the overall metrics, the metrics in drift bins and the target purity in drift bins to
OUT/bkg_ellipse_summary.txt, and the efficiencies versus drift to OUT/bkg_ellipse_vs_drift.pdf.

Usage (repo root, ~/CERN/env active):  python studies/anode/bkg_ellipse_compare.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import awkward as ak
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import uproot  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "nhit"))
from nhit_compare import load_run, run_metrics, style, wilson  # noqa: E402

DATA = Path("/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM")
RUNS = DATA / "anode/bkg_ellipse/runs"
OUT = DATA / "anode/bkg_ellipse/compare"
SAMPLES = {"with_bkg_3hits_v11": "100 cm (full stat.)",
           "with_bkg_3hits_v11_matched": "100 cm (same events)",
           "with_bkg_3hits_v11_ellipses200": "200 cm"}
COLORS = {"with_bkg_3hits_v11_matched": "#257de0", "with_bkg_3hits_v11_ellipses200": "#f47230"}
ANODE_X = 325.04
DRIFT_BINS = [0, 100, 200, 300, 400, 500, 600, 700]
METRICS = ["n_test", "mean_candidates", "eff_oracle", "eff_ranker", "eff_lambda", "eff_maxpe", "cond_ranker",
           "eff_classifier_90", "eff_classifier_95", "eff_classifier_99", "pur_classifier_95",
           "auc_classifier", "eff_ranker_p1_95"]


def target_purity(sample_file: Path) -> pd.DataFrame:
    """Target flash (max PE x purity, preselected, plane 0) of the largest-charge cluster of each event."""
    a = uproot.open(sample_file)["solarnuana/SolarNuAnaTree"].arrays(
        ["Event", "Flag", "Charge", "SignalParticleX", "AdjOpFlashPE", "AdjOpFlashPur", "AdjOpFlashPlane",
         "AdjOpFlashPreselection", "AdjOpFlashNHits"])
    idx = pd.DataFrame({"i": np.arange(len(a)), "ev": ak.to_numpy(a.Event), "fl": ak.to_numpy(a.Flag),
                        "q": ak.to_numpy(a.Charge)})
    a = a[idx.sort_values("q", ascending=False).drop_duplicates(["ev", "fl"]).i.sort_values().to_numpy()]
    ok = (a.AdjOpFlashPur > 0) & (a.AdjOpFlashPlane == 0) & (a.AdjOpFlashPreselection > 0)
    score = ak.where(ok, a.AdjOpFlashPE * a.AdjOpFlashPur, -1)
    j = ak.argmax(score, axis=1, keepdims=True)
    has = ak.to_numpy(ak.fill_none(ak.max(score, axis=1), -1) > 0)
    return pd.DataFrame({"drift": ANODE_X - ak.to_numpy(a.SignalParticleX), "has_target": has,
                         "purity": np.where(has, ak.to_numpy(ak.fill_none(ak.firsts(a.AdjOpFlashPur[j]), 0)), np.nan),
                         "nhits": np.where(has, ak.to_numpy(ak.fill_none(ak.firsts(a.AdjOpFlashNHits[j]), 0)), np.nan)})


def by_drift(ev: pd.DataFrame) -> pd.DataFrame:
    g = ev.groupby(pd.cut(ev.drift, DRIFT_BINS), observed=True)
    return g.agg(n=("oracle_any", "size"), oracle=("oracle_any", "mean"), ranker=("model_any", "mean"),
                 clf95=("clf95_any", "mean"), candidates=("n_candidates", "mean"))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    runs = {s: load_run(RUNS / s, 3, "ellipse", label) for s, label in SAMPLES.items()}
    lines = []
    table = pd.DataFrame([run_metrics(r) for r in runs.values()]).set_index("name")
    lines.append("Overall (test events; [lo, hi] = Wilson 68%)")
    for c in METRICS:
        cells = [f"{table.loc[n, c]:.3f}" + (f" [{table.loc[n, c + '_lo']:.3f},{table.loc[n, c + '_hi']:.3f}]"
                                            if c + "_lo" in table else "") for n in table.index]
        lines.append(f"{c:20s} " + "  ".join(f"{x:26s}" for x in cells))
    lines.append("columns: " + " | ".join(table.index))
    for s, r in runs.items():
        lines += ["", f"{SAMPLES[s]}: test events in drift bins [cm]", by_drift(r["events"]).round(3).T.to_string()]
    for s in SAMPLES:
        tp = target_purity(Path(f"{RUNS / s}/SolarNuAnaMerged.root"))
        g = tp.groupby(pd.cut(tp.drift, DRIFT_BINS), observed=True)
        t = pd.DataFrame({"clusters": g.size(), "has_target": g.has_target.mean(),
                          "purity_median": g.purity.median(),
                          "nhits_median": g.nhits.median()})
        lines += ["", f"{SAMPLES[s]}: target flash of the largest-charge cluster, all events",
                  t.round(3).T.to_string()]
    text = "\n".join(lines) + "\n"
    (OUT / "bkg_ellipse_summary.txt").write_text(text)
    print(text)

    centers = 0.5 * (np.array(DRIFT_BINS[:-1]) + np.array(DRIFT_BINS[1:]))
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8), sharex=True)
    for s, color in COLORS.items():
        t = by_drift(runs[s]["events"])
        for ax, col in zip(axes, ["oracle", "ranker", "clf95"]):
            k = (t[col] * t.n).round().to_numpy()
            p, lo, hi = wilson(k, t.n.to_numpy())
            ax.errorbar(centers, p, yerr=[p - lo, hi - p], color=color, marker="o", ms=4, lw=2, capsize=0,
                        label=SAMPLES[s])
    for ax, title in zip(axes, ["target among candidates", "ranker picks the target",
                                "accepted and correct (classifier, 95% purity)"]):
        style(ax, "drift distance from the anode [cm]", "fraction of test events", title)
        ax.set_ylim(0, 1.02)
    axes[0].legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "bkg_ellipse_vs_drift.pdf")
    fig.savefig(OUT / "bkg_ellipse_vs_drift.png", dpi=150)


if __name__ == "__main__":
    main()
