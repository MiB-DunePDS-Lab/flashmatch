"""MLL defaults for SolarNuAna, VD: the flash-building reruns (OpFlashAlgoRad, OpFlashAlgoMaxTime)
against the nominal production, on the background sample, walls neglected.

DIR/<production>/<config>/ are vd_cathode.sh runs (lambda, then clf) on each production, all with
the parametrizer of the 400 cm base run. The reference is the 400 cm production restricted to the
events of the reruns (bkg_matched_subset.py), so the trainings have the same size. event_id is an
entry index, so events are matched across productions by their truth key (true energy and
position, as ellipse_closure.py). Per production and configuration:
  - all common events: candidates per cluster, Oracle, lambda', wrong match, no candidate;
  - common test events: Oracle, GBDT, lambda', Default and the classifier at 90/95/99% purity
    (mean of the run and its retrainings in <production>/seeds/<config>/);
  - paired differences to the reference (event bootstrap, 68%; classifier also the error of the
    seed mean), overall and in 100 cm drift bins.

Usage (repo root, ~/CERN/env active):
    python studies/defaults/flash_params.py DIR [--ref nominal_matched] [--configs r200_n6 r300_n6]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "anode"))
import bkg_steps_plots as B  # noqa: E402
from ellipse_compare import DRIFT_BINS, bootstrap_diff, config_events  # noqa: E402
from mll_scan import load_events  # noqa: E402

ALL_COLS = ["oracle", "lambda", "wrong", "none"]
TEST_COLS = ["oracle_any", "model_any", "nll_any", "maxpe_any", "clf90", "clf95", "clf99"]


def load(scan: Path, config: str):
    """All events, test events and per-seed classifier outcomes of one run, indexed by the truth
    key; events whose key repeats are dropped."""
    ev = load_events(scan / config)
    key = pd.Series([f"{e:.3f}_{x:.2f}_{y:.2f}_{z:.2f}" for e, x, y, z in
                     zip(ev.e_true, ev.x_true, ev.y_true, ev.z_true)], index=ev.index)
    key = key[~key.duplicated(keep=False)]

    def rekey(df: pd.DataFrame) -> pd.DataFrame:
        df = df[df.index.isin(key.index)]
        return df.set_axis(key.loc[df.index].to_numpy(), axis=0)

    test, clf, _ = config_events(scan, config)
    return rekey(ev), rekey(test), [rekey(c) for c in clf]


def value(df: pd.DataFrame, c: str) -> pd.Series:
    return (df[c] > 0).astype(float) if c.endswith("_any") else df[c].astype(float)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("dir", type=Path)
    parser.add_argument("--ref", default="nominal_matched")
    parser.add_argument("--configs", nargs="+", default=["r200_n6", "r300_n6"])
    args = parser.parse_args()
    prods = [args.ref] + sorted(d.name for d in args.dir.iterdir()
                                if d.name not in (args.ref, "inputs") and (d / args.configs[0]).is_dir())
    rng = np.random.default_rng(B.BOOTSTRAP_SEED)
    lines = []
    for config in args.configs:
        data = {p: load(args.dir / p, config) for p in prods}
        common = data[args.ref][0].index
        common_test = data[args.ref][1].index
        for p in prods[1:]:
            common = common.intersection(data[p][0].index)
            common_test = common_test.intersection(data[p][1].index)
        ev = {p: d[0].loc[common] for p, d in data.items()}
        test = {p: d[1].loc[common_test] for p, d in data.items()}
        clf = {p: [c.loc[common_test] for c in d[2]] for p, d in data.items()}
        idx = rng.integers(0, len(common), size=(B.N_BOOTSTRAP, len(common)))
        tidx = rng.integers(0, len(common_test), size=(B.N_BOOTSTRAP, len(common_test)))

        lines += [f"=== {config}: {len(common)} common events, {len(common_test)} common test events",
                  f"{'production':16s} {'cand.':>6s} " + " ".join(f"{c:>7s}" for c in ALL_COLS)
                  + " | " + " ".join(f"{c:>10s}" for c in TEST_COLS)]
        for p in prods:
            lines.append(f"{p:16s} {ev[p].n_candidates.mean():6.1f} "
                         + " ".join(f"{ev[p][c].mean():7.3f}" for c in ALL_COLS) + " | "
                         + " ".join(f"{value(test[p], c).mean():10.3f}" for c in TEST_COLS))

        lines += ["", f"Paired differences to {args.ref} [points]: event bootstrap (68%); classifier also +- seed mean",
                  f"{'production':16s} {'cand.':>11s} " + " ".join(f"{c:>11s}" for c in ALL_COLS)
                  + " | " + " ".join(f"{c:>15s}" for c in TEST_COLS)]
        for p in prods[1:]:
            cells = [f"{ev[p].n_candidates.mean() / ev[args.ref].n_candidates.mean() - 1:+6.0%}"]
            for c in ALL_COLS:
                m, e = bootstrap_diff(ev[args.ref][c], ev[p][c], idx)
                cells.append(f"{100 * m:+.2f}+-{100 * e:.2f}")
            cells.append("|")
            for c in TEST_COLS:
                m, e = bootstrap_diff(value(test[args.ref], c), value(test[p], c), tidx)
                cell = f"{100 * m:+.1f}+-{100 * e:.1f}"
                if c.startswith("clf"):
                    k = min(len(clf[args.ref]), len(clf[p]))
                    per_seed = np.array([(clf[p][i][c].astype(float) - clf[args.ref][i][c].astype(float)).mean()
                                         for i in range(k)])
                    cell += f"+-{100 * per_seed.std(ddof=1) / np.sqrt(k):.1f}" if k > 1 else ""
                cells.append(cell)
            lines.append(f"{p:16s} " + " ".join(f"{x:>11s}" if x != "|" else x for x in cells))

        for p in prods[1:]:
            lines += ["", f"{config}: {args.ref} -> {p} in drift bins [cm], points (all events: lambda', wrong; "
                          "test events: classifier)",
                      f"{'drift':>8s} {'events':>6s} {'lambda':>9s} {'wrong':>9s} {'test':>5s} "
                      + " ".join(f"{c:>9s}" for c in ("clf90", "clf95", "clf99"))]
            for lo, hi in zip(DRIFT_BINS[:-1], DRIFT_BINS[1:]):
                sel = ((ev[args.ref].drift >= lo) & (ev[args.ref].drift < hi)).to_numpy()
                tsel = ((test[args.ref].drift >= lo) & (test[args.ref].drift < hi)).to_numpy()
                sidx = rng.integers(0, sel.sum(), size=(B.N_BOOTSTRAP, sel.sum()))
                tsidx = rng.integers(0, tsel.sum(), size=(B.N_BOOTSTRAP, tsel.sum()))
                cells = [f"{100 * m:+.1f}+-{100 * e:.1f}" for m, e in
                         (bootstrap_diff(ev[args.ref][c][sel], ev[p][c][sel], sidx) for c in ("lambda", "wrong"))]
                cells += [f"{100 * m:+.0f}+-{100 * e:.0f}" for m, e in
                          (bootstrap_diff(value(test[args.ref], c)[tsel], value(test[p], c)[tsel], tsidx)
                           for c in ("clf90", "clf95", "clf99"))]
                lines.append(f"{f'{lo}-{hi}':>8s} {sel.sum():6d} {cells[0]:>9s} {cells[1]:>9s} {tsel.sum():5d} "
                             + " ".join(f"{x:>9s}" for x in cells[2:]))
        lines.append("")

    text = "\n".join(lines)
    (args.dir / "flash_params_summary.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
