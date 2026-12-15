"""Matching performance versus the minimum NHits per flash, new workflow (no MLL_Calibrator).

Run folders under STUDY (= vd_testing_MLL_FM/nhit_study_v2):
  scan_3hits/minhits_N            offline cut N on the full 3-hit sample (reference scan)
  scan_3hits/minhits_N_halftrain  same features, ranker and classifier trained on half of
                                  the train/validation events (studies/nhit/train_fraction.py)
  scan_3hits/minhits_N_parprod    same, with the likelihood parametrization of the N-hit production
  scan_half/minhits_N             offline cut N on the half-stat 3-hit sample (new workflow)
  prod/<sample>                   full chain on each production
and, for the old workflow (MLL_Calibrator, electron lifetime 11400 us),
  vd_testing_MLL_FM/with_bkg_3hits_half_stat/nhit_scan/minhits_N.
Runs on the same feature events (same event_tree) share the test events, so their
differences are paired (event bootstrap).

Usage (repo root, ~/CERN/env active):  python studies/nhit/nhit_compare_v2.py
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nhit_compare import (C_PAR, C_PROD, C_SCAN, METHOD_COLORS, N_RAMP, PURITY_TARGETS,  # noqa: E402
                          load_run, run_metrics, step_file, style, wilson)

DATA = Path("/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM")
STUDY = DATA / "nhit_study_v2"
OUT = STUDY / "compare"
OLD_SCAN = DATA / "with_bkg_3hits_half_stat/nhit_scan"
PRODUCTIONS = {"with_bkg_3hits": 3, "with_bkg_3hits_half_stat": 3, "with_bkg_4hits": 4, "with_bkg_5hits": 5,
               "with_bkg": 6}
N_BOOTSTRAP = 1000
SEED = 12345
C_HALF, C_OLD, C_TRAIN = "#00b894", "#9c9c9c", "#f2a600"
ISO_TARGETS = [0.90, 0.95, 0.99]
PAIR_COLS = ["oracle_any", "model_any", "nll_any", "maxpe_any", "clf95_any", "acc95_any", "n_candidates"]


def collect() -> list[dict]:
    runs = []
    for kind, folder, tag in [("scan", STUDY / "scan_3hits", ""), ("scan_half", STUDY / "scan_half", ""),
                              ("old_half", OLD_SCAN, "")]:
        for d in sorted(folder.glob("minhits_*")):
            mt = re.fullmatch(r"minhits_(\d+)(.*)", d.name)
            n, suffix = int(mt.group(1)), mt.group(2)
            if kind == "old_half" and suffix:
                continue
            k = {"": kind, "_halftrain": "halftrain", "_parprod": "parprod"}.get(suffix)
            ms = re.fullmatch(r"_seed(\d+)", suffix)
            if ms and kind == "scan" and ms.group(1) != "571":
                k = "seed"
            if k is None:
                continue
            r = load_run(d, n, k, f"{k} N={n}{suffix if k == 'seed' else ''}")
            if r:
                r["seed"] = int(ms.group(1)) if k == "seed" else 571
                runs.append(add_scores(r))
    for name, n in PRODUCTIONS.items():
        r = load_run(STUDY / "prod" / name, n, "production", f"production {name}")
        if r:
            runs.append(add_scores(r))
        r = load_run(DATA / name, n, "old_production", f"OLD production {name}")
        if r:
            runs.append(add_scores(r))
    return runs


def add_scores(run: dict) -> dict:
    """Attach the stage-2 probability p_any and the ranker correctness to the test events."""
    mq = pd.read_csv(step_file(run["folder"], "MatchQuality", "test_events.csv")).sort_values("event_id")
    ev = run["events"]
    ev["p_any"] = np.nan_to_num(mq["p_any"].to_numpy(float), nan=-1.0)
    ev["correct_any"] = mq["correct_any"].to_numpy(int)
    return run


def iso_eff(p: np.ndarray, correct: np.ndarray, target: float) -> float:
    """Largest efficiency (over all events) at test purity >= target for a cut on p.

    The calibrated probability has ties (isotonic steps); inside a tied block a
    fraction of the events is accepted, i.e. the efficiency-purity curve is
    interpolated linearly in (accepted, correct) between block ends.
    """
    order = np.argsort(-p, kind="stable")
    ps, cs = p[order], correct[order].astype(float)
    ends = np.flatnonzero(np.r_[ps[1:] != ps[:-1], True])
    k, c = ends + 1.0, np.cumsum(cs)[ends]
    k0, c0 = np.r_[0.0, k[:-1]], np.r_[0.0, c[:-1]]
    best = c[c >= target * k]
    denom = target * (k - k0) - (c - c0)
    with np.errstate(divide="ignore", invalid="ignore"):
        f = (c0 - target * k0) / denom
    cross = (denom != 0) & (f > 0) & (f < 1)
    best = np.r_[best, c0[cross] + f[cross] * (c - c0)[cross], 0.0]
    return float(best.max() / len(p))


def iso_metrics(run: dict, rng) -> dict:
    ev = run["events"]
    p, c = ev["p_any"].to_numpy(), ev["correct_any"].to_numpy()
    idx = rng.integers(0, len(p), size=(N_BOOTSTRAP, len(p)))
    out = {}
    for t in ISO_TARGETS:
        key = f"iso_{int(round(t * 100))}"
        boot = np.array([iso_eff(p[i], c[i], t) for i in idx])
        out[key], out[f"{key}_lo"], out[f"{key}_hi"] = iso_eff(p, c, t), *np.percentile(boot, [16, 84])
    return out


def find(runs, kind, n):
    return next((r for r in runs if r["kind"] == kind and r["N"] == n), None)


def paired(a: dict, b: dict, rng) -> dict | None:
    """Mean of (a - b) per event with bootstrap error; None if the test events differ."""
    ea, eb = a["events"], b["events"]
    if not np.array_equal(ea["event_id"].to_numpy(), eb["event_id"].to_numpy()):
        return None
    idx = rng.integers(0, len(ea), size=(N_BOOTSTRAP, len(ea)))
    row = {"a": a["name"], "b": b["name"], "N": a["N"], "n_test": len(ea)}
    for col in PAIR_COLS:
        d = ea[col].to_numpy(float) - eb[col].to_numpy(float)
        row[f"d_{col}"], row[f"d_{col}_err"] = d.mean(), d[idx].mean(axis=1).std()
    pa, ca, pb, cb = (x.to_numpy() for x in (ea["p_any"], ea["correct_any"], eb["p_any"], eb["correct_any"]))
    for t in ISO_TARGETS:
        key = f"iso_{int(round(t * 100))}"
        d = np.array([iso_eff(pa[i], ca[i], t) - iso_eff(pb[i], cb[i], t) for i in idx])
        row[f"d_{key}"], row[f"d_{key}_err"] = iso_eff(pa, ca, t) - iso_eff(pb, cb, t), d.std()
    return row


SEED_METRICS = ["eff_oracle", "eff_ranker", "cond_ranker", "pur_ranker", "eff_lambda", "eff_classifier_90",
                "eff_classifier_95", "eff_classifier_99", "iso_90", "iso_95", "iso_99", "auc_classifier"]


def seed_study(runs: list[dict], m: pd.DataFrame, rng) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Training variance from the retrainings with other seeds (same features, same split).

    Returns per-N mean and std over seeds of each metric, and per-N seed-averaged
    differences to N=6 with errors: test-sample bootstrap (default seed) and
    seed spread / sqrt(n_seeds), added in quadrature."""
    sm = m[m["kind"].isin(["scan", "seed"])].copy()
    sm["seed"] = [r.get("seed", 571) for r in runs if r["kind"] in ("scan", "seed")]
    if sm["seed"].nunique() < 2:
        return pd.DataFrame(), pd.DataFrame()
    stats = sm.groupby("N")[SEED_METRICS].agg(["mean", "std", "count"])
    stats.columns = [f"{a}_{b}" for a, b in stats.columns]
    stats = stats.reset_index()
    rows = []
    ref = sm[sm["N"] == 6].set_index("seed")
    for n, g in sm[sm["N"] != 6].groupby("N"):
        g = g.set_index("seed")
        common = g.index.intersection(ref.index)
        boot = paired(find(runs, "scan", n), find(runs, "scan", 6), rng)
        row = {"N": n, "n_seeds": len(common)}
        for col in SEED_METRICS:
            d = (g.loc[common, col] - ref.loc[common, col]).to_numpy(float)
            bkey = {"eff_oracle": "d_oracle_any", "eff_ranker": "d_model_any", "eff_lambda": "d_nll_any",
                    "iso_90": "d_iso_90", "iso_95": "d_iso_95", "iso_99": "d_iso_99",
                    "eff_classifier_95": "d_clf95_any"}.get(col)
            b = boot[f"{bkey}_err"] if bkey else np.nan
            row.update({f"d_{col}": d.mean(), f"d_{col}_seedstd": d.std(ddof=1), f"d_{col}_boot": b,
                        f"d_{col}_err": np.sqrt(np.nan_to_num(b) ** 2 + d.var(ddof=1) / len(d))})
        rows.append(row)
    return stats, pd.DataFrame(rows)


def plot_seed_differences(sd: pd.DataFrame, stats: pd.DataFrame):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
    sd = sd.sort_values("N")
    for col, lab, color in [("eff_oracle", "oracle coverage", METHOD_COLORS["oracle"]),
                            ("eff_ranker", "ranker, accept all", METHOD_COLORS["ranker"]),
                            ("eff_lambda", "$\\lambda'$, accept all", METHOD_COLORS["lambda"]),
                            ("iso_90", "classifier at test purity 0.90", "#0f4a96"),
                            ("iso_95", "classifier at test purity 0.95", C_PAR)]:
        axes[0].errorbar(sd["N"], sd[f"d_{col}"], yerr=sd[f"d_{col}_err"], marker="o", ms=5, lw=1.6, capsize=2,
                         color=color, label=lab)
    axes[0].axhline(0, color="#9c9c9c", lw=0.8)
    style(axes[0], "minimum NHits per flash, N", "efficiency(N) - efficiency(6)",
          "Seed-averaged paired differences to N=6 (full 3-hit sample)")
    axes[0].legend(fontsize=7, frameon=False)
    st = stats.sort_values("N")
    for col, lab, color in [("eff_ranker", "ranker, accept all", METHOD_COLORS["ranker"]),
                            ("iso_90", "classifier at test purity 0.90", "#0f4a96"),
                            ("iso_95", "classifier at test purity 0.95", C_PAR),
                            ("eff_classifier_95", "classifier, development threshold 0.95", "#9c9c9c")]:
        axes[1].plot(st["N"], st[f"{col}_std"], marker="o", ms=5, lw=1.6, color=color, label=lab)
    style(axes[1], "minimum NHits per flash, N", "standard deviation over training seeds",
          "Training variance (5 seeds, same events)")
    axes[1].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    return fig


# -----------------------------------------------------------------------------
# Plots
# -----------------------------------------------------------------------------

def errbar(ax, t, col, color, marker, ls, label, dx=0.0, ms=5):
    t = t.dropna(subset=[col]) if col in t else t.iloc[0:0]
    if t.empty:
        return
    yerr = None
    if f"{col}_lo" in t:
        yerr = np.vstack([(t[col] - t[f"{col}_lo"]).to_numpy(float), (t[f"{col}_hi"] - t[col]).to_numpy(float)])
    ax.errorbar(t["N"].to_numpy(float) + dx, t[col].to_numpy(float), yerr=yerr, color=color, marker=marker, ms=ms,
                ls=ls, lw=1.6, capsize=2, label=label)


def plot_summary(m: pd.DataFrame):
    scan = m[m["kind"] == "scan"].sort_values("N")
    prod = m[(m["kind"] == "production")].sort_values("N")
    par = m[m["kind"] == "parprod"].sort_values("N")
    half = m[m["kind"] == "halftrain"].sort_values("N")
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.5))
    xl = "minimum NHits per flash, N"
    ax = axes[0, 0]
    for meth, lab in [("oracle", "oracle coverage"), ("ranker", "LambdaRank ranker"), ("lambda", "$\\lambda'$"),
                      ("maxpe", "max PE")]:
        errbar(ax, scan, f"eff_{meth}", METHOD_COLORS[meth], "o", "-", f"{lab} (offline, full 3-hit)")
        errbar(ax, prod, f"eff_{meth}", METHOD_COLORS[meth], "s", "none", None, dx=0.15)
    style(ax, xl, "efficiency (all events)", "End-to-end efficiency, accept every match (squares: productions)")
    ax.legend(fontsize=6.5, frameon=False)
    ax = axes[0, 1]
    for meth, lab in [("ranker", "LambdaRank ranker"), ("lambda", "$\\lambda'$"), ("maxpe", "max PE")]:
        errbar(ax, scan, f"cond_{meth}", METHOD_COLORS[meth], "o", "-", f"{lab} (offline, full 3-hit)")
        errbar(ax, prod, f"cond_{meth}", METHOD_COLORS[meth], "s", "none", None, dx=0.15)
    style(ax, xl, "efficiency / oracle coverage", "Conditional efficiency (squares: productions)")
    ax.legend(fontsize=6.5, frameon=False)
    ax = axes[0, 2]
    errbar(ax, scan, "mean_candidates", C_SCAN, "o", "-", "offline, full 3-hit sample")
    errbar(ax, prod, "mean_candidates", C_PROD, "s", "none", "productions", dx=0.15)
    style(ax, xl, "mean candidates per event", "Candidate flashes per event (test set)")
    ax.legend(fontsize=7, frameon=False)
    for ax, target in zip(axes[1], PURITY_TARGETS):
        key = f"iso_{int(round(target * 100))}"
        errbar(ax, scan, key, C_SCAN, "o", "-", "offline, full 3-hit")
        errbar(ax, half, key, C_TRAIN, "^", "none", "offline, half training sample", dx=-0.15)
        errbar(ax, par, key, C_PAR, "D", "none", "offline, production likelihood param.", dx=0.3)
        errbar(ax, prod, key, C_PROD, "s", "none", "productions", dx=0.15)
        wp = scan.rename(columns={f"eff_classifier_{int(round(target * 100))}": "wp"})[["N", "wp"]]
        ax.plot(wp["N"], wp["wp"], color=C_SCAN, ls="--", lw=1, label="offline, development threshold")
        key = f"ranker_p1_{int(round(target * 100))}"
        errbar(ax, scan, f"eff_{key}", "#9c9c9c", "o", ":", "ranker top-probability cut, offline")
        style(ax, xl, "efficiency (all events)", f"Stage-2 classifier efficiency at test purity {target:.2f}")
        ax.legend(fontsize=6.5, frameon=False)
    fig.tight_layout()
    return fig


def plot_paired(d: pd.DataFrame, title: str, ylabel: str):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    d = d.sort_values("N")
    for col, lab, color in [("d_oracle_any", "oracle coverage", METHOD_COLORS["oracle"]),
                            ("d_model_any", "ranker, accept all", METHOD_COLORS["ranker"]),
                            ("d_nll_any", "$\\lambda'$, accept all", METHOD_COLORS["lambda"]),
                            ("d_maxpe_any", "max PE, accept all", METHOD_COLORS["maxpe"]),
                            ("d_iso_95", "classifier at test purity 0.95", C_PAR)]:
        axes[0].errorbar(d["N"], d[col], yerr=d[f"{col}_err"], marker="o", ms=5, lw=1.6, capsize=2, color=color,
                         label=lab)
    axes[0].axhline(0, color="#9c9c9c", lw=0.8)
    style(axes[0], "minimum NHits per flash, N", ylabel, title)
    axes[0].legend(fontsize=7, frameon=False)
    axes[1].errorbar(d["N"], d["d_n_candidates"], yerr=d["d_n_candidates_err"], marker="o", ms=5, lw=1.6, capsize=2,
                     color=C_SCAN)
    axes[1].axhline(0, color="#9c9c9c", lw=0.8)
    style(axes[1], "minimum NHits per flash, N", "difference of candidates per event", "Candidates per event")
    fig.tight_layout()
    return fig


def plot_vs_truth(runs: list[dict]):
    variables = {"drift": ("true drift distance [cm]", np.linspace(0, 650, 9)),
                 "e_true": ("true neutrino energy [MeV]", np.linspace(0, 32, 9))}
    show = [r for r in runs if r["kind"] == "scan" and r["N"] in (3, 6, 10)]
    show += [r for r in runs if r["kind"] == "production" and r["N"] == 6]
    figs = []
    for var, (xlabel, bins) in variables.items():
        fig, axes = plt.subplots(1, 3, figsize=(15, 4))
        c = 0.5 * (bins[1:] + bins[:-1])
        for r in show:
            ev = r["events"]
            nb, _ = np.histogram(ev[var], bins)
            prod = r["kind"] == "production"
            kw = dict(color=C_PROD if prod else N_RAMP[r["N"]], marker="s" if prod else "o", ms=4, capsize=2,
                      lw=0 if prod else 1.5, elinewidth=1, label=r["name"])
            for ax, col in zip(axes, ["oracle_any", "model_any", "clf95_any"]):
                k, _ = np.histogram(ev[var], bins, weights=ev[col].astype(float))
                p, lo, hi = wilson(k, nb)
                ax.errorbar(c + (3 if prod else 0), p, yerr=[p - lo, hi - p], **kw)
        for ax, ttl in zip(axes, ["Oracle coverage", "Ranker efficiency (accept all)",
                                  "Classifier efficiency at purity 0.95"]):
            style(ax, xlabel, "efficiency (all events)", ttl)
        axes[0].legend(fontsize=6.5, frameon=False)
        fig.tight_layout()
        figs.append((f"vs_{var}", fig))
    return figs


# -----------------------------------------------------------------------------
# Tables
# -----------------------------------------------------------------------------

COLS = [("n_test", "{:>6d}"), ("mean_candidates", "{:>7.2f}"), ("frac_no_candidate", "{:>7.3f}"),
        ("eff_oracle", "{:>7.4f}"), ("eff_ranker", "{:>7.4f}"), ("cond_ranker", "{:>7.4f}"),
        ("pur_ranker", "{:>7.4f}"), ("eff_lambda", "{:>7.4f}"), ("cond_lambda", "{:>7.4f}"),
        ("eff_maxpe", "{:>7.4f}"), ("eff_classifier_90", "{:>7.4f}"), ("eff_classifier_95", "{:>7.4f}"),
        ("eff_classifier_99", "{:>7.4f}"), ("pur_classifier_95", "{:>7.4f}"), ("auc_classifier", "{:>7.4f}"),
        ("iso_90", "{:>7.4f}"), ("iso_95", "{:>7.4f}"), ("iso_99", "{:>7.4f}")]
HEADS = ["ntest", "<cand>", "nocand", "oracle", "rk eff", "rk cond", "rk pur", "lam eff", "lamcond", "maxpe",
         "clf@.90", "clf@.95", "clf@.99", "pur@.95", "clf AUC", "iso.90", "iso.95", "iso.99"]
KIND_TITLES = [("scan", "Offline scan, full 3-hit sample (reference)"),
               ("halftrain", "Offline, full 3-hit sample, half training sample"),
               ("parprod", "Offline, full 3-hit sample, likelihood parametrization of the N-hit production"),
               ("scan_half", "Offline scan, half-stat 3-hit sample, new workflow"),
               ("old_half", "Offline scan, half-stat 3-hit sample, OLD workflow (MLL_Calibrator, 11400 us)"),
               ("production", "Productions, full chain"),
               ("old_production", "Productions, OLD workflow (outputs in the sample folders)")]
PAIR_TITLES = {"n6": "Paired differences vs N=6 (full 3-hit scan)",
               "train": "Full minus half training sample (same test events)",
               "par": "Production minus 3-hit likelihood parametrization (same test events)",
               "workflow": "New minus old workflow (half-stat 3-hit sample, same test events)",
               "workflow_prod": "New minus old workflow, productions (same test events)"}


def write_tables(path: Path, m: pd.DataFrame, pairs: dict[str, pd.DataFrame]):
    with path.open("w") as h:
        h.write("Flash matching vs minimum NHits per flash, new workflow (correct = purity > 0)\n"
                "eff: fraction of ALL test events with a correct accepted match; cond: eff / oracle;\n"
                "pur: purity accepting every match; clf@p: stage-2 classifier efficiency at purity target p.\n\n")
        for kind, title in KIND_TITLES:
            t = m[m["kind"] == kind].sort_values("N")
            if t.empty:
                continue
            h.write(f"== {title}\n{'run':<36}{'N':>3} " + " ".join(f"{x:>7}" for x in HEADS) + "\n")
            for _, r in t.iterrows():
                vals = [(f"{'-':>7}" if pd.isna(r.get(c)) else f.format(int(r[c]) if c == "n_test" else r[c])).rjust(7)
                        for c, f in COLS]
                h.write(f"{r['name']:<36}{int(r['N']):>3} " + " ".join(vals) + "\n")
            h.write("\n")
        for key, d in pairs.items():
            if d.empty:
                continue
            h.write(f"== {PAIR_TITLES[key]}; bootstrap errors\n")
            for _, r in d.sort_values("N").iterrows():
                h.write(f"N={int(r['N']):>2} (n={int(r['n_test'])}): " + "  ".join(
                    f"d {c.replace('_any', '')} {r['d_' + c]:+.4f}+-{r['d_' + c + '_err']:.4f}"
                    for c in PAIR_COLS[:-1] + [f"iso_{int(round(t * 100))}" for t in ISO_TARGETS])
                    + f"  d<cand> {r['d_n_candidates']:+.2f}+-{r['d_n_candidates_err']:.2f}\n")
            h.write("\n")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    runs = collect()
    rng = np.random.default_rng(SEED)
    m = pd.DataFrame([{**run_metrics(r), **iso_metrics(r, rng)} for r in runs])
    pairs = {"n6": [], "train": [], "par": [], "workflow": [], "workflow_prod": []}
    ref6 = find(runs, "scan", 6)
    for r in runs:
        n = r["N"]
        if r["kind"] == "scan" and ref6 and n != 6:
            pairs["n6"].append(paired(r, ref6, rng))
        if r["kind"] == "halftrain" and find(runs, "scan", n):
            pairs["train"].append(paired(find(runs, "scan", n), r, rng))
        if r["kind"] == "parprod" and find(runs, "scan", n):
            pairs["par"].append(paired(r, find(runs, "scan", n), rng))
        if r["kind"] == "scan_half" and find(runs, "old_half", n):
            pairs["workflow"].append(paired(r, find(runs, "old_half", n), rng))
        if r["kind"] == "production":
            old = next((o for o in runs if o["kind"] == "old_production"
                        and o["name"] == "OLD " + r["name"]), None)
            if old:
                pairs["workflow_prod"].append(paired(r, old, rng))
    pairs = {k: pd.DataFrame([x for x in v if x is not None]) for k, v in pairs.items()}

    seed_stats, seed_diff = seed_study(runs, m, rng)
    if not seed_stats.empty:
        seed_stats.to_csv(OUT / "nhit_compare_v2_seed_stats.csv", index=False)
        seed_diff.to_csv(OUT / "nhit_compare_v2_seed_differences.csv", index=False)
    m.to_csv(OUT / "nhit_compare_v2_metrics.csv", index=False)
    for k, d in pairs.items():
        d.to_csv(OUT / f"nhit_compare_v2_pairs_{k}.csv", index=False)
    write_tables(OUT / "nhit_compare_v2_summary.txt", m, pairs)

    figures = [("summary", plot_summary(m))]
    if not pairs["n6"].empty:
        figures.append(("paired_vs_n6", plot_paired(pairs["n6"], "Paired differences to N=6 (full 3-hit sample)",
                                                     "efficiency(N) - efficiency(6)")))
    if not pairs["workflow"].empty:
        figures.append(("workflow", plot_paired(pairs["workflow"], "New minus old workflow (half-stat sample)",
                                                 "efficiency(new) - efficiency(old)")))
    if not seed_diff.empty:
        figures.append(("seed_differences", plot_seed_differences(seed_diff, seed_stats)))
    figures += plot_vs_truth(runs)
    with PdfPages(OUT / "nhit_compare_v2.pdf") as pdf:
        for name, fig in figures:
            pdf.savefig(fig)
            fig.savefig(OUT / f"nhit_compare_v2_{name}.png", dpi=150)
            fig.savefig(OUT / f"nhit_compare_v2_{name}.pdf")
            plt.close(fig)
    if not seed_diff.empty:
        with (OUT / "nhit_compare_v2_summary.txt").open("a") as h:
            h.write("== Training seeds (full 3-hit scan): mean +- std over seeds\n")
            for _, r in seed_stats.iterrows():
                h.write(f"N={int(r['N']):>2} ({int(r['eff_ranker_count'])} seeds): " + "  ".join(
                    f"{c} {r[c + '_mean']:.4f}+-{r[c + '_std']:.4f}" for c in SEED_METRICS) + "\n")
            h.write("\n== Seed-averaged differences to N=6: mean +- total error "
                    "[test bootstrap, seed std of a single training]\n")
            for _, r in seed_diff.iterrows():
                h.write(f"N={int(r['N']):>2}: " + "  ".join(
                    f"d {c} {r['d_' + c]:+.4f}+-{r['d_' + c + '_err']:.4f} "
                    f"[{r['d_' + c + '_boot']:.4f},{r['d_' + c + '_seedstd']:.4f}]" for c in SEED_METRICS) + "\n")
    print((OUT / "nhit_compare_v2_summary.txt").read_text())


if __name__ == "__main__":
    main()
