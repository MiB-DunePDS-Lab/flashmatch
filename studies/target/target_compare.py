"""Effect of the target (cheat) flash definition on the likelihood and on the matching.

Variants, all on with_bkg_3hits with the same events and the same train/test split:
  A "matched"       : SolarNuAna MatchedOpFlash (code before the change): NHits-study
                      production run, seeds from scan_3hits/minhits_3_seedS;
  B "max_pe"        : offline target, largest PE among the cluster's own flashes;
  C "max_signal_pe" : offline target, largest PE x purity.
A -> B is the fix of the inherited-flash bug, B -> C the change of criterion.

Part 1, likelihood construction: likelihood events whose flash changes, the per-bin
lognormal parameters and their trends, the hit probability, and the per-candidate NLL
in the feature files.
Part 2, matching: ranker, lambda', max-PE and classifier, for "any" (purity > 0) and
"target" (label 2 of each variant). Differences are paired on the test events,
averaged over 5 training seeds; errors = test-event bootstrap (default seed) and seed
spread / sqrt(5) in quadrature.

Usage (repo root, ~/CERN/env active):  python studies/target/target_compare.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import uproot  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "studies/nhit"))
from nhit_compare import load_run, step_file, style  # noqa: E402
from nhit_compare_v2 import add_scores, iso_eff  # noqa: E402

DATA = Path("/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM")
STUDY = DATA / "target_study"
OUT = STUDY / "compare"
SAMPLE = "with_bkg_3hits"
SEEDS = [1, 2, 3, 4]
VARIANTS = {
    "matched": {"main": DATA / "nhit_study_v2/prod" / SAMPLE,
                "seeds": [DATA / f"nhit_study_v2/scan_3hits/minhits_3_seed{s}" for s in SEEDS],
                "label": "A: SolarNuAna MatchedOpFlash", "color": "#9c9c9c"},
    "max_pe": {"main": STUDY / "max_pe" / SAMPLE,
               "seeds": [STUDY / "max_pe" / f"{SAMPLE}_seed{s}" for s in SEEDS],
               "label": "B: offline max PE", "color": "#f47230"},
    "max_signal_pe": {"main": STUDY / "max_signal_pe" / SAMPLE,
                      "seeds": [STUDY / "max_signal_pe" / f"{SAMPLE}_seed{s}" for s in SEEDS],
                      "label": "C: offline max PE x purity", "color": "#257de0"},
}
PAIRS = [("max_pe", "matched"), ("max_signal_pe", "max_pe"), ("max_signal_pe", "matched")]
ISO = [0.90, 0.95, 0.99]
N_BOOTSTRAP = 1000
SEED = 12345


def root_file(folder: Path, step: str, suffix: str = "") -> Path:
    found = [p for p in folder.glob(f"MLL_{step}_*{suffix}.root")]
    if len(found) != 1:
        raise RuntimeError(f"{folder}: MLL_{step}_*{suffix}.root -> {found}")
    return found[0]


# -----------------------------------------------------------------------------
# Part 1: likelihood construction
# -----------------------------------------------------------------------------

def likelihood_events(folder: Path) -> pd.DataFrame:
    t = uproot.open(root_file(folder, "Distributions"))["tpc_pds_tree"]
    a = t.arrays(["iev", "charge", "time_tpc", "time_pds", "e_reco", "reco_pes"], library="ak")
    df = pd.DataFrame({k: np.asarray(a[k]) for k in ["iev", "charge", "time_tpc", "time_pds", "e_reco"]})
    df["sum_pe"] = np.asarray(np.sum(a["reco_pes"], axis=1))
    return df


def compare_likelihood_events(dfs: dict[str, pd.DataFrame]) -> list[str]:
    key = ["iev", "charge", "time_tpc"]
    lines = ["Likelihood events (fm_distributions tpc_pds_tree):"]
    for v, df in dfs.items():
        lines.append(f"  {v:<14s} {len(df):6d} events")
    for a, b in PAIRS:
        m = dfs[a].merge(dfs[b], on=key, how="outer", suffixes=("_a", "_b"), indicator=True)
        both = m[m["_merge"] == "both"]
        changed = (both["time_pds_a"] != both["time_pds_b"]) | (both["sum_pe_a"] != both["sum_pe_b"])
        lines.append(f"  {a} vs {b}: only in {a} {(m['_merge'] == 'left_only').sum()}, only in {b} "
                     f"{(m['_merge'] == 'right_only').sum()}, common {len(both)}, flash changed {changed.sum()}")
    return lines


def parametrizer(folder: Path) -> dict:
    import ROOT
    f = ROOT.TFile.Open(str(root_file(folder, "Parametrizer")))
    out = {}
    for g in ("g_par1", "g_par2"):
        gr = f.Get(g)
        n = gr.GetN()
        out[g] = (np.array([gr.GetX()[i] for i in range(n)]), np.array([gr.GetY()[i] for i in range(n)]),
                  np.array([gr.GetEY()[i] for i in range(n)]))
    for fn in ("f_par1_trend", "f_par2_trend"):
        tf = f.Get(fn)
        out[fn] = np.array([tf.GetParameter(i) for i in range(tf.GetNpar())])
        out[fn + "_err"] = np.array([tf.GetParError(i) for i in range(tf.GetNpar())])
        out[fn + "_eval"] = np.array([tf.Eval(x) for x in (20., 50., 100., 200., 400.)])
    eff = f.Get("he_hit_prob")
    nb = eff.GetTotalHistogram().GetNbinsX()
    out["hit_prob"] = (np.array([eff.GetTotalHistogram().GetBinCenter(i) for i in range(1, nb + 1)]),
                       np.array([eff.GetEfficiency(i) for i in range(1, nb + 1)]),
                       np.array([eff.GetTotalHistogram().GetBinContent(i) for i in range(1, nb + 1)]))
    f.Close()
    return out


def parametrizer_lines(pars: dict[str, dict]) -> list[str]:
    lines = ["", "Lognormal trends evaluated at expected PE = 20, 50, 100, 200, 400:"]
    for fn, lab in (("f_par1_trend", "log(MPV)"), ("f_par2_trend", "sigma")):
        for v, p in pars.items():
            lines.append(f"  {lab:<9s} {v:<14s} " + " ".join(f"{x:8.4f}" for x in p[fn + "_eval"]))
    lines += ["", "Per-bin fits (g_par1, g_par2): max |difference| / error over common bins:"]
    for a, b in PAIRS:
        for g in ("g_par1", "g_par2"):
            xa, ya, ea = pars[a][g]
            xb, yb, eb = pars[b][g]
            common, ia, ib = np.intersect1d(xa, xb, return_indices=True)
            pull = np.abs(ya[ia] - yb[ib]) / np.hypot(ea[ia], eb[ib])
            lines.append(f"  {a} vs {b} {g}: {len(common)} bins, max |d| {np.abs(ya[ia] - yb[ib]).max():.4f}, "
                         f"max pull {pull.max():.2f}, mean pull {pull.mean():.2f}")
        ha, hb = pars[a]["hit_prob"], pars[b]["hit_prob"]
        ok = (ha[2] > 100) & (hb[2] > 100)
        lines.append(f"  {a} vs {b} hit probability: max |d| {np.abs(ha[1][ok] - hb[1][ok]).max():.4f} "
                     f"(bins with > 100 entries)")
    return lines


def feature_nll(folder: Path) -> pd.DataFrame:
    t = uproot.open(root_file(folder, "Features", "_preselected"))["feature_tree"]
    return t.arrays(["event_id", "total_pe", "nll", "my_label"], library="pd")


def nll_lines(feats: dict[str, pd.DataFrame]) -> list[str]:
    lines = ["", "Feature files (all events, all candidates):"]
    for a, b in PAIRS:
        fa, fb = feats[a], feats[b]
        if len(fa) != len(fb) or not np.array_equal(fa["event_id"], fb["event_id"]) \
                or not np.array_equal(fa["total_pe"], fb["total_pe"]):
            lines.append(f"  {a} vs {b}: candidate rows differ, skipped")
            continue
        rel = np.abs(fa["nll"] - fb["nll"]) / np.abs(fb["nll"])
        sel_a = fa.loc[fa.groupby("event_id")["nll"].idxmin()].set_index("event_id")
        sel_b = fb.loc[fb.groupby("event_id")["nll"].idxmin()].set_index("event_id")
        flip = sel_a["total_pe"] != sel_b["total_pe"]
        lab = (fa["my_label"] == 2) != (fb["my_label"] == 2)
        n_ev = fa["event_id"].nunique()
        lines.append(f"  {a} vs {b}: |dNLL|/NLL median {rel.median():.2e}, 99% {rel.quantile(0.99):.2e}; "
                     f"lambda' choice changes in {flip.sum()} / {n_ev} events; label-2 rows changed "
                     f"{lab.sum()} (events {fa.loc[lab, 'event_id'].nunique()})")
    return lines


def plot_parametrizer(pars: dict[str, dict], pdf: PdfPages):
    fig, axes = plt.subplots(2, 3, figsize=(14, 7.5), gridspec_kw={"height_ratios": [2, 1]}, sharex="col")
    ref = pars["matched"]
    for j, (key, lab) in enumerate((("g_par1", "log(MPV)"), ("g_par2", "sigma"))):
        for v, p in pars.items():
            x, y, e = p[key]
            axes[0, j].errorbar(x, y, e, fmt="o", ms=3, color=VARIANTS[v]["color"], label=VARIANTS[v]["label"])
            if v != "matched":
                common, ia, ib = np.intersect1d(x, ref[key][0], return_indices=True)
                axes[1, j].plot(common, y[ia] - ref[key][1][ib], "o", ms=3, color=VARIANTS[v]["color"])
        axes[0, j].set_xscale("log")
        style(axes[0, j], "", lab, "lognormal per-bin fit")
        style(axes[1, j], "expected PE", f"{lab} - A", None)
    for v, p in pars.items():
        x, y, n = p["hit_prob"]
        ok = n > 100
        axes[0, 2].plot(x[ok], y[ok], "o", ms=3, color=VARIANTS[v]["color"])
        if v != "matched":
            axes[1, 2].plot(x[ok], y[ok] - ref["hit_prob"][1][ok], "o", ms=3, color=VARIANTS[v]["color"])
    axes[0, 2].set_xscale("log")
    style(axes[0, 2], "", "hit probability", "P(hit | expected PE)")
    style(axes[1, 2], "expected PE", "difference to A", None)
    axes[0, 0].legend(fontsize=8)
    fig.tight_layout()
    pdf.savefig(fig)
    fig.savefig(OUT / "target_compare_likelihood.pdf")
    plt.close(fig)


# -----------------------------------------------------------------------------
# Part 2: matching performance
# -----------------------------------------------------------------------------

EVENT_COLS = {"ranker": "model", "lambda": "nll", "maxpe": "maxpe", "oracle": "oracle"}


def load_variant(v: str) -> list[dict]:
    runs = []
    for i, folder in enumerate([VARIANTS[v]["main"]] + VARIANTS[v]["seeds"]):
        r = load_run(folder, 3, v, f"{v} {folder.name}")
        if r is None:
            raise RuntimeError(f"missing ML outputs in {folder}")
        mq = pd.read_csv(step_file(folder, "MatchQuality", "test_events.csv")).sort_values("event_id")
        r = add_scores(r)
        r["events"]["p_target"] = np.nan_to_num(mq["p_target"].to_numpy(float), nan=-1.0)
        r["events"]["correct_target"] = mq["correct_target"].to_numpy(int)
        r["seed"] = 571 if i == 0 else SEEDS[i - 1]
        runs.append(r)
    return runs


def metrics(ev: pd.DataFrame) -> dict:
    out = {}
    for d in ("any", "target"):
        for m, col in EVENT_COLS.items():
            out[f"{m}_{d}"] = ev[f"{col}_{d}"].mean()
        p, c = ev[f"p_{d}"].to_numpy(), ev[f"correct_{d}"].to_numpy()
        for t in ISO:
            out[f"iso{int(round(t * 100))}_{d}"] = iso_eff(p, c, t)
    return out


def boot_errors(ea: pd.DataFrame, eb: pd.DataFrame, rng) -> dict:
    idx = rng.integers(0, len(ea), size=(N_BOOTSTRAP, len(ea)))
    out = {}
    for d in ("any", "target"):
        for m, col in EVENT_COLS.items():
            diff = ea[f"{col}_{d}"].to_numpy(float) - eb[f"{col}_{d}"].to_numpy(float)
            out[f"{m}_{d}"] = diff[idx].mean(axis=1).std()
        pa, ca = ea[f"p_{d}"].to_numpy(), ea[f"correct_{d}"].to_numpy()
        pb, cb = eb[f"p_{d}"].to_numpy(), eb[f"correct_{d}"].to_numpy()
        for t in ISO:
            diff = [iso_eff(pa[i], ca[i], t) - iso_eff(pb[i], cb[i], t) for i in idx[:300]]
            out[f"iso{int(round(t * 100))}_{d}"] = float(np.std(diff))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    lines = []

    dfs = {v: likelihood_events(c["main"]) for v, c in VARIANTS.items()}
    lines += compare_likelihood_events(dfs)
    pars = {v: parametrizer(c["main"]) for v, c in VARIANTS.items()}
    lines += parametrizer_lines(pars)
    lines += nll_lines({v: feature_nll(c["main"]) for v, c in VARIANTS.items()})

    runs = {v: load_variant(v) for v in VARIANTS}
    ref_ids = runs["matched"][0]["events"]["event_id"].to_numpy()
    for v, rs in runs.items():
        for r in rs:
            if not np.array_equal(r["events"]["event_id"].to_numpy(), ref_ids):
                raise RuntimeError(f"{r['folder']}: test events differ from the baseline")
    table = pd.DataFrame([{"variant": v, "seed": r["seed"], **metrics(r["events"])}
                          for v, rs in runs.items() for r in rs])
    table.to_csv(OUT / "target_compare_metrics.csv", index=False)
    cols = [c for c in table.columns if c not in ("variant", "seed")]
    mean, std = table.groupby("variant")[cols].mean(), table.groupby("variant")[cols].std()

    lines += ["", f"Matching on {len(ref_ids)} test events: mean over 5 seeds (seed std) [%]",
              f"  {'metric':<16s}" + "".join(f"{v:>22s}" for v in VARIANTS)]
    for c in cols:
        lines.append(f"  {c:<16s}" + "".join(f"{100 * mean.loc[v, c]:13.2f} ({100 * std.loc[v, c]:4.2f})"
                                               for v in VARIANTS))
    rows = []
    lines += ["", "Paired differences [points]: seed-averaged, error = bootstrap (+) seed spread/sqrt(5)"]
    for a, b in PAIRS:
        be = boot_errors(runs[a][0]["events"], runs[b][0]["events"], rng)
        ta = table[table.variant == a].set_index("seed")[cols]
        tb = table[table.variant == b].set_index("seed")[cols]
        d = ta - tb.loc[ta.index]
        row = {"a": a, "b": b}
        txt = []
        for c in cols:
            err = np.sqrt(be[c] ** 2 + d[c].var(ddof=1) / len(d))
            row[c], row[f"{c}_err"] = d[c].mean(), err
            txt.append(f"{c} {100 * d[c].mean():+.2f}+-{100 * err:.2f}")
        rows.append(row)
        lines.append(f"  {a} - {b}:")
        for i in range(0, len(txt), 4):
            lines.append("     " + "   ".join(txt[i:i + 4]))
    pd.DataFrame(rows).to_csv(OUT / "target_compare_differences.csv", index=False)

    with PdfPages(OUT / "target_compare.pdf") as pdf:
        plot_parametrizer(pars, pdf)
    (OUT / "target_compare_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
