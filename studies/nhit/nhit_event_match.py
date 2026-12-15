"""Event-by-event check of the offline NHits cut against the productions.

Events of different productions are matched on their truth (energy, vertex);
the per-event tables are those of nhit_flash_study.root. For each production
with cut N0 and each N >= N0, the candidates and the signal-candidate flag of
the production are compared with those of a lower-cut reference sample.

Usage: python studies/nhit/nhit_event_match.py STUDY_ROOT REF_SAMPLE SAMPLE [SAMPLE ...]
"""
import sys
import numpy as np
import pandas as pd
import uproot

KEY = ["e_true", "x_true", "y_true", "z_true"]
path, ref_name, names = sys.argv[1], sys.argv[2], sys.argv[3:]
with uproot.open(path) as f:
    tables = {n: f[f"events_{n}"].arrays(library="pd") for n in [ref_name] + names}
ref = tables[ref_name]
print(f"{ref_name}: {len(ref)} events, {ref.duplicated(KEY).sum()} duplicated keys")
for n in names:
    t = tables[n]
    m = t.merge(ref, on=KEY, suffixes=("", "_ref"), validate="one_to_one")
    print(f"\n== {n}: {len(t)} events, {len(m)} matched to {ref_name}")
    print(f"   n_flash_all identical: {np.mean(m['n_flash_all'] == m['n_flash_all_ref']):.5f}   "
          f"has_sig_a identical: {np.mean(m['has_sig_a'] == m['has_sig_a_ref']):.5f}")
    for N in [3, 4, 5, 6, 8, 10]:
        c, s = f"n_cand_N{N}", f"has_sig_c_N{N}"
        if c not in t or c + "_ref" not in m:
            continue
        same_c = np.mean(m[c] == m[c + "_ref"])
        same_s = np.mean(m[s] == m[s + "_ref"])
        print(f"   N={N:>2}: candidates identical in {same_c:.5f}, signal-candidate flag identical in {same_s:.5f}; "
              f"<cand> {m[c].mean():.3f} vs {m[c + '_ref'].mean():.3f}, cov(c) {m[s].mean():.4f} vs {m[s + '_ref'].mean():.4f}")
