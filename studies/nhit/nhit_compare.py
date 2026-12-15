"""Compare flash-matching performance versus the minimum NHits per flash.

Collects, for every run folder, the outputs of fm_LightGBM.py and
fm_match_quality.py:
  * offline scan runs  <scan_dir>/minhits_N[suffix]   (studies/nhit/nhit_scan.sh),
    all built on the same events, so differences between N are paired;
  * production samples (cut applied in SolarNuAna), independent events.

"Correct" = the selected flash has purity > 0 ("any" definition).  The
"target" definition is not used: with an offline cut the cheat flash of the
production can be removed, so label 2 is not comparable between runs.

Usage (repo root, ~/CERN/env active):
    python studies/nhit/nhit_compare.py
    python studies/nhit/nhit_compare.py --scan-dir DIR --productions DIR6:6 DIR4:4 --out DIR
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

DATA = Path("/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM")
DEFAULT_SCAN = DATA / "with_bkg_3hits_half_stat/nhit_scan"
# The 3-hit production is the offline N=3 run (identical feature files), so it is not listed.
DEFAULT_PRODUCTIONS = [f"{DATA / 'with_bkg'}:6", f"{DATA / 'with_bkg_4hits'}:4", f"{DATA / 'with_bkg_5hits'}:5"]
DEFAULT_OUT = DATA / "nhit_study"
REF_N = 6
N_BOOTSTRAP = 500
SEED = 12345
PURITY_TARGETS = [0.90, 0.95, 0.99]

N_RAMP = {3: "#84b9f3", 4: "#519ced", 5: "#257de0", 6: "#1b64be", 8: "#0f4a96", 10: "#0e3d7e"}
C_SCAN, C_PROD, C_PAR = "#257de0", "#f47230", "#6a4ce2"
METHOD_COLORS = {"oracle": "#9c9c9c", "ranker": "#257de0", "lambda": "#00b894", "maxpe": "#f2a600"}


def wilson(k, n, z=1.0):
    k, n = np.asarray(k, float), np.asarray(n, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = k / n
        d = 1 + z**2 / n
        c = (p + z**2 / (2 * n)) / d
        h = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / d
    return p, c - h, c + h


def step_file(folder: Path, step: str, what: str) -> Path | None:
    """MLL_<step>_<geom>[_charge]_preselected_<what> in folder (_charge: tag before the cleanup)."""
    pattern = re.compile(rf"MLL_{step}_[a-z0-9]+(_charge)?_preselected_{re.escape(what)}")
    found = sorted(p for p in folder.glob(f"MLL_{step}_*") if pattern.fullmatch(p.name))
    if len(found) > 1:
        raise RuntimeError(f"{folder}: several MLL_{step}_*_{what}")
    return found[0] if found else None


def load_run(folder: Path, n: int, kind: str, name: str) -> dict | None:
    lgb_events = step_file(folder, "LightGBM", "test_events.csv")
    mq_events = step_file(folder, "MatchQuality", "test_events.csv")
    wp = step_file(folder, "MatchQuality", "working_points.csv")
    if not (lgb_events and mq_events and wp):
        return None
    ev = pd.read_csv(lgb_events).sort_values("event_id").reset_index(drop=True)
    mq = pd.read_csv(mq_events).sort_values("event_id").reset_index(drop=True)
    if not np.array_equal(ev["event_id"].to_numpy(), mq["event_id"].to_numpy()):
        raise RuntimeError(f"{folder}: LightGBM and MatchQuality test events differ")
    ev["clf95_any"] = (mq["accepted_any"] == 1) & (mq["correct_any"] == 1)
    ev["acc95_any"] = mq["accepted_any"] == 1
    return {"folder": folder, "N": n, "kind": kind, "name": name, "events": ev,
            "wp": pd.read_csv(wp)}


def run_metrics(run: dict) -> dict:
    ev, wp = run["events"], run["wp"]
    n = len(ev)
    has_cand = (ev["n_candidates"] > 0).sum()
    out = {"name": run["name"], "kind": run["kind"], "N": run["N"], "n_test": n,
           "mean_candidates": ev["n_candidates"].mean(),
           "frac_no_candidate": (ev["n_candidates"] == 0).mean()}
    for method, col in [("oracle", "oracle_any"), ("ranker", "model_any"), ("lambda", "nll_any"),
                        ("maxpe", "maxpe_any")]:
        k = ev[col].sum()
        p, lo, hi = wilson(k, n)
        out.update({f"eff_{method}": p, f"eff_{method}_lo": lo, f"eff_{method}_hi": hi})
        if method != "oracle":
            p, lo, hi = wilson(k, ev["oracle_any"].sum())
            out.update({f"cond_{method}": p, f"cond_{method}_lo": lo, f"cond_{method}_hi": hi})
            p, lo, hi = wilson(k, has_cand)
            out.update({f"pur_{method}": p, f"pur_{method}_lo": lo, f"pur_{method}_hi": hi})
    any_wp = wp[wp["definition"] == "any"]
    for method in ["classifier", "ranker_p1"]:
        for target in PURITY_TARGETS:
            r = any_wp[(any_wp["method"] == method) & np.isclose(any_wp["purity_target"].astype(float), target)]
            if r.empty:
                continue
            r = r.iloc[0]
            key = f"{method}_{int(round(target * 100))}"
            out.update({f"eff_{key}": r["test_efficiency"], f"eff_{key}_lo": r["test_efficiency_lo"],
                        f"eff_{key}_hi": r["test_efficiency_hi"], f"pur_{key}": r["test_purity"],
                        f"auc_{method}": r["test_auc"]})
    return out


def paired_differences(runs: list[dict], ref: dict, rng) -> pd.DataFrame:
    """Per-event paired bootstrap of (run - reference) on identical test events."""
    rows = []
    ref_ev = ref["events"]
    for run in runs:
        ev = run["events"]
        if run is ref or not np.array_equal(ev["event_id"].to_numpy(), ref_ev["event_id"].to_numpy()):
            continue
        idx = rng.integers(0, len(ev), size=(N_BOOTSTRAP, len(ev)))
        row = {"name": run["name"], "N": run["N"]}
        for col in ["oracle_any", "model_any", "nll_any", "maxpe_any", "clf95_any", "n_candidates"]:
            d = ev[col].to_numpy(float) - ref_ev[col].to_numpy(float)
            row[f"d_{col}"] = d.mean()
            row[f"d_{col}_err"] = d[idx].mean(axis=1).std()
        rows.append(row)
    return pd.DataFrame(rows)


# -----------------------------------------------------------------------------
# Plots
# -----------------------------------------------------------------------------

def style(ax, xlabel, ylabel, title):
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.25, linewidth=0.6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def errbar(ax, t, col, color, marker, ls, label, dx=0.0):
    if t.empty or col not in t:
        return
    t = t.dropna(subset=[col])
    yerr = None
    if f"{col}_lo" in t:
        yerr = np.vstack([(t[col] - t[f"{col}_lo"]).to_numpy(float), (t[f"{col}_hi"] - t[col]).to_numpy(float)])
    ax.errorbar(t["N"].to_numpy(float) + dx, t[col].to_numpy(float), yerr=yerr, color=color, marker=marker, ms=5, ls=ls, lw=1.6,
                capsize=2, label=label)


def plot_summary(m: pd.DataFrame):
    scan = m[m["kind"] == "scan"].sort_values("N")
    prod = m[m["kind"] == "production"].sort_values("N")
    par = m[m["kind"] == "scan_par"]
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.5))
    xl = "minimum NHits per flash, N"

    ax = axes[0, 0]
    for meth, lab in [("oracle", "oracle coverage"), ("ranker", "LambdaRank ranker"), ("lambda", "$\\lambda'$"),
                      ("maxpe", "max PE")]:
        errbar(ax, scan, f"eff_{meth}", METHOD_COLORS[meth], "o", "-", f"{lab} (offline scan)")
        errbar(ax, prod, f"eff_{meth}", METHOD_COLORS[meth], "s", "none", f"{lab} (production)", dx=0.12)
    style(ax, xl, "efficiency (all events)", "End-to-end efficiency, accept every match")
    ax.legend(fontsize=6.5, frameon=False, ncol=2)

    ax = axes[0, 1]
    for meth, lab in [("ranker", "LambdaRank ranker"), ("lambda", "$\\lambda'$"), ("maxpe", "max PE")]:
        errbar(ax, scan, f"cond_{meth}", METHOD_COLORS[meth], "o", "-", f"{lab} (offline scan)")
        errbar(ax, prod, f"cond_{meth}", METHOD_COLORS[meth], "s", "none", f"{lab} (production)", dx=0.12)
    style(ax, xl, "efficiency / oracle coverage", "Conditional efficiency (a signal candidate exists)")
    ax.legend(fontsize=6.5, frameon=False)

    ax = axes[0, 2]
    errbar(ax, scan, "mean_candidates", C_SCAN, "o", "-", "offline scan (3-hit sample)")
    errbar(ax, prod, "mean_candidates", C_PROD, "s", "none", "production samples", dx=0.12)
    style(ax, xl, "mean candidates per event", "Candidate flashes per event (test set)")
    ax.legend(fontsize=7, frameon=False)

    for ax, target in zip([axes[1, 0], axes[1, 1], axes[1, 2]], PURITY_TARGETS):
        key = f"classifier_{int(round(target * 100))}"
        errbar(ax, scan, f"eff_{key}", C_SCAN, "o", "-", "stage-2 classifier, offline scan")
        errbar(ax, prod, f"eff_{key}", C_PROD, "s", "none", "stage-2 classifier, production", dx=0.12)
        errbar(ax, par, f"eff_{key}", C_PAR, "D", "none", "offline N=6, 6-hit likelihood param.", dx=-0.12)
        key = f"ranker_p1_{int(round(target * 100))}"
        errbar(ax, scan, f"eff_{key}", "#9c9c9c", "o", "--", "ranker top probability cut, offline scan")
        style(ax, xl, "efficiency (all events)", f"Efficiency at purity target {target:.2f}")
        ax.legend(fontsize=6.5, frameon=False)
    fig.tight_layout()
    return fig


def plot_differences(d: pd.DataFrame):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    d = d.sort_values("N")
    for col, lab, color in [("d_oracle_any", "oracle coverage", METHOD_COLORS["oracle"]),
                            ("d_model_any", "ranker, accept all", METHOD_COLORS["ranker"]),
                            ("d_nll_any", "$\\lambda'$, accept all", METHOD_COLORS["lambda"]),
                            ("d_clf95_any", "classifier at purity 0.95", "#6a4ce2")]:
        axes[0].errorbar(d["N"], d[col], yerr=d[f"{col}_err"], marker="o", ms=5, lw=1.6, capsize=2,
                         color=color, label=lab)
    axes[0].axhline(0, color="#9c9c9c", lw=0.8)
    style(axes[0], "minimum NHits per flash, N", f"efficiency(N) - efficiency(N={REF_N})",
          "Paired differences on the same test events")
    axes[0].legend(fontsize=7, frameon=False)
    axes[1].errorbar(d["N"], d["d_n_candidates"], yerr=d["d_n_candidates_err"], marker="o", ms=5, lw=1.6,
                     capsize=2, color=C_SCAN)
    axes[1].axhline(0, color="#9c9c9c", lw=0.8)
    style(axes[1], "minimum NHits per flash, N", f"<candidates>(N) - <candidates>(N={REF_N})",
          "Paired difference of candidates per event")
    fig.tight_layout()
    return fig


def plot_vs_truth(runs: list[dict]):
    variables = {"e_true": ("true neutrino energy [MeV]", np.linspace(0, 32, 9)),
                 "drift": ("true drift distance [cm]", np.linspace(0, 650, 9))}
    show = [r for r in runs if r["kind"] == "scan" and r["N"] in (3, 6, 10)]
    show += [r for r in runs if r["kind"] == "production"]
    figs = []
    for var, (xlabel, bins) in variables.items():
        fig, axes = plt.subplots(1, 3, figsize=(15, 4))
        c = 0.5 * (bins[1:] + bins[:-1])
        for r in show:
            ev = r["events"]
            if var not in ev:
                continue
            nb, _ = np.histogram(ev[var], bins)
            prod = r["kind"] == "production"
            color = C_PROD if prod else N_RAMP.get(r["N"], C_SCAN)
            kw = dict(color=color, marker="s" if prod else "o", ms=4, capsize=2, lw=0 if prod else 1.5,
                      elinewidth=1, label=r["name"])
            for ax, col in zip(axes, ["oracle_any", "model_any", "clf95_any"]):
                k, _ = np.histogram(ev[var], bins, weights=ev[col].astype(float))
                p, lo, hi = wilson(k, nb)
                ax.errorbar(c + (3 if prod else 0), p, yerr=[p - lo, hi - p], **kw)
        for ax, ttl in zip(axes, ["Oracle coverage", "Ranker efficiency (accept all)",
                                  "Classifier efficiency at purity 0.95"]):
            style(ax, xlabel, "efficiency (all events)", ttl)
        axes[0].legend(fontsize=6.5, frameon=False)
        fig.tight_layout()
        figs.append((var, fig))
    return figs


def write_table(path: Path, m: pd.DataFrame, d: pd.DataFrame):
    cols = [("N", "{:>3}"), ("n_test", "{:>6}"), ("mean_candidates", "{:>7.2f}"), ("frac_no_candidate", "{:>7.3f}"),
            ("eff_oracle", "{:>7.4f}"), ("eff_ranker", "{:>7.4f}"), ("cond_ranker", "{:>7.4f}"),
            ("pur_ranker", "{:>7.4f}"), ("eff_lambda", "{:>7.4f}"), ("cond_lambda", "{:>7.4f}"),
            ("eff_maxpe", "{:>7.4f}"), ("eff_classifier_90", "{:>7.4f}"), ("eff_classifier_95", "{:>7.4f}"),
            ("eff_classifier_99", "{:>7.4f}"), ("auc_classifier", "{:>7.4f}")]
    heads = ["N", "ntest", "<cand>", "nocand", "oracle", "rk eff", "rk cond", "rk pur", "lam eff", "lamcond",
             "maxpe", "clf@.90", "clf@.95", "clf@.99", "clf AUC"]
    with path.open("w") as h:
        h.write("Flash-matching performance vs minimum NHits per flash  (correct = purity > 0)\n")
        h.write("eff: fraction of ALL test events (incl. no candidates) with a correct accepted match;\n"
                "cond: eff / oracle coverage; pur: purity when every match is accepted;\n"
                "clf@p: stage-2 classifier efficiency at purity target p (threshold from development data).\n\n")
        for kind, title in [("scan", "Offline scan on the 3-hit sample (same events for every N)"),
                            ("scan_par", "Offline scan, 6-hit likelihood parametrization"),
                            ("production", "Production samples (independent events)")]:
            t = m[m["kind"] == kind].sort_values("N")
            if t.empty:
                continue
            h.write(f"== {title}\n{'run':<34}" + " ".join(f"{x:>7}" for x in heads) + "\n")
            for _, r in t.iterrows():
                vals = []
                for (c, f), hd in zip(cols, heads):
                    v = r.get(c, np.nan)
                    vals.append(f"{'-':>7}" if pd.isna(v) else f.format(int(v) if c in ("N", "n_test") else v).rjust(7))
                h.write(f"{r['name']:<34}" + " ".join(vals) + "\n")
            h.write("\n")
        if not d.empty:
            h.write(f"== Paired differences vs N={REF_N} (offline scan, same test events; bootstrap errors)\n")
            for _, r in d.sort_values("N").iterrows():
                h.write(f"N={int(r['N']):>2}: d<cand> {r['d_n_candidates']:+6.2f}+-{r['d_n_candidates_err']:.2f}  "
                        f"d oracle {r['d_oracle_any']:+.4f}+-{r['d_oracle_any_err']:.4f}  "
                        f"d ranker {r['d_model_any']:+.4f}+-{r['d_model_any_err']:.4f}  "
                        f"d lambda {r['d_nll_any']:+.4f}+-{r['d_nll_any_err']:.4f}  "
                        f"d clf@.95 {r['d_clf95_any']:+.4f}+-{r['d_clf95_any_err']:.4f}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--scan-dir", type=Path, default=DEFAULT_SCAN)
    parser.add_argument("--productions", nargs="*", default=DEFAULT_PRODUCTIONS,
                        help="production folders as PATH:CUT (missing ones are skipped)")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    runs = []
    for folder in sorted(args.scan_dir.glob("minhits_*")):
        mt = re.fullmatch(r"minhits_(\d+)(.*)", folder.name)
        n, suffix = int(mt.group(1)), mt.group(2)
        run = load_run(folder, n, "scan_par" if suffix else "scan", f"offline N={n}{suffix}")
        if run:
            runs.append(run)
    for spec in args.productions:
        path, cut = spec.rsplit(":", 1)
        run = load_run(Path(path), int(cut), "production", f"production {Path(path).name}")
        if run:
            runs.append(run)
        else:
            print(f"skipping {path}: outputs not found")
    if not runs:
        raise SystemExit("no runs found")

    m = pd.DataFrame([run_metrics(r) for r in runs])
    ref = next((r for r in runs if r["kind"] == "scan" and r["N"] == REF_N), None)
    d = paired_differences([r for r in runs if r["kind"] == "scan"], ref, np.random.default_rng(SEED)) \
        if ref else pd.DataFrame()

    m.to_csv(args.out / "nhit_compare_metrics.csv", index=False)
    if not d.empty:
        d.to_csv(args.out / "nhit_compare_paired_differences.csv", index=False)
    write_table(args.out / "nhit_compare_summary.txt", m, d)

    figures = [("summary", plot_summary(m))]
    if not d.empty:
        figures.append(("paired_differences", plot_differences(d)))
    figures += [(f"vs_{v}", f) for v, f in plot_vs_truth(runs)]
    with PdfPages(args.out / "nhit_compare.pdf") as pdf:
        for name, fig in figures:
            pdf.savefig(fig)
            fig.savefig(args.out / f"nhit_compare_{name}.png", dpi=150)
            fig.savefig(args.out / f"nhit_compare_{name}.pdf")
            plt.close(fig)
    print((args.out / "nhit_compare_summary.txt").read_text())


if __name__ == "__main__":
    main()
