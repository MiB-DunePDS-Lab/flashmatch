"""Closure test of the offline ellipse: compare the fm_maker outputs of two runs on their common events.

Events are matched by their rounded true energy and position. For each common event the
event row (n_adj_flashes, n_candidates, has_label1/2, has_target) and the set of candidate
rows (time_diff, total_pe, nhits, label, nll, distance and the neighbour counts) must be identical, e.g.
for the 200 cm production with adj_ellipse_r = [100] against the 100 cm production, when
both use the same parametrizer.

Usage (repo root, ~/CERN/env active):
    python studies/anode/ellipse_closure.py RUN_A RUN_B
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import uproot

EVENT_COLS = ["n_adj_flashes", "n_candidates", "has_label1", "has_label2", "has_target"]
ROW_COLS = ["time_diff", "total_pe", "nhits", "my_label", "nll", "flash_cluster_dist", "n_close_flashes",
            "n_near_flashes", "dt_nearest_flash"]


def load(run: Path):
    path = next(run.glob("MLL_Features_*.root"))
    with uproot.open(path) as f:
        ev = f["event_tree"].arrays(["event_id", "e_true", "x_true", "y_true", "z_true"] + EVENT_COLS, library="pd")
        rows = f["feature_tree"].arrays(["event_id"] + ROW_COLS, library="pd")
    ev["key"] = list(zip(ev.e_true.round(3), ev.x_true.round(2), ev.y_true.round(2), ev.z_true.round(2)))
    dup = ev.key.duplicated(keep=False)
    if dup.any():
        print(f"{run.name}: {dup.sum()} rows with a repeated truth key dropped")
        ev = ev[~dup]
    cand = {i: sorted(zip(*(np.round(g[c].to_numpy(float), 3) for c in ROW_COLS)))
            for i, g in rows.groupby("event_id")}
    return dict(zip(ev.key, ev.to_dict("records"))), cand


def main():
    a, b = (Path(x) for x in sys.argv[1:3])
    ev_a, cand_a = load(a)
    ev_b, cand_b = load(b)
    common = [k for k in ev_a if k in ev_b]
    same_event = same_rows = 0
    bad = []
    for key in common:
        ra, rb = ev_a[key], ev_b[key]
        ok_event = all(ra[c] == rb[c] for c in EVENT_COLS)
        ok_rows = cand_a.get(ra["event_id"], []) == cand_b.get(rb["event_id"], [])
        same_event += ok_event
        same_rows += ok_rows
        if not (ok_event and ok_rows) and len(bad) < 5:
            bad.append((key, {c: (ra[c], rb[c]) for c in EVENT_COLS}))
    print(f"{a.name}: {len(ev_a)} events, {b.name}: {len(ev_b)} events, common {len(common)}")
    print(f"identical event rows: {same_event}/{len(common)}, identical candidate rows: {same_rows}/{len(common)}")
    for key, diff in bad:
        print("  mismatch", key, diff)
    sys.exit(0 if same_event == same_rows == len(common) else 1)


if __name__ == "__main__":
    main()
