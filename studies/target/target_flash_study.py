"""Flash-level comparison of the two cheat-target definitions (DUNE VD).

The target (cheat) flash of a cluster is chosen among its adjacent flashes that
pass the SolarNuAna preselection, lie on plane 0 and have purity > 0:
  * "pe"     : largest total PE (SolarNuAna's FlashMatchBy: cheat, MatchedOpFlash*);
  * "sig_pe" : largest PE x purity, i.e. largest signal PE (purity is PE-weighted).
Population: the largest-charge cluster of every event (event index = event_id of
the fm_maker event_tree). The "pe" target rebuilt offline is checked against the
stored MatchedOpFlash.

Usage (repo root, ~/CERN/env active):
    python studies/target/target_flash_study.py [--sample configs/x.json] [--out DIR]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import awkward as ak
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import uproot  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "studies/nhit"))
from nhit_flash_study import binned_fraction, binned_mean, max_charge_indices, style, wilson  # noqa: E402

DEFAULT_SAMPLE = REPO / "configs/vd_nuecc_with_bkg_3hits.json"
DEFAULT_OUT = Path("/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM/target_study/flash")
FLASH = ["PE", "Pur", "Plane", "Preselection", "Time", "NHits", "RecoX", "RecoY", "RecoZ"]
BRANCHES = (["Event", "Charge", "Time", "SignalParticleE", "SignalParticleX", "MatchedOpFlashPE",
             "MatchedOpFlashTime", "MatchedOpFlashPur", "MatchedOpFlashCorrectly"]
            + [f"AdjOpFlash{k}" for k in FLASH])
C_PE, C_SIG = "#f47230", "#257de0"


def load(sample_json: Path) -> tuple[ak.Array, float]:
    cfg = json.loads(sample_json.read_text())
    geom = json.loads((sample_json.parent / f"{cfg['geom_identifier']}.json").read_text())
    with uproot.open(Path(cfg["input_dir"]) / "SolarNuAnaMerged.root") as f:
        tree = f["solarnuana/SolarNuAnaTree"]
        s = tree.arrays(["Event", "Charge"], library="np")
        arr = tree.arrays(BRANCHES)[max_charge_indices(s["Event"], s["Charge"])]
    return arr, float(geom["anode_x"])


def pick(arr: ak.Array, score: ak.Array) -> ak.Array:
    """Index of the eligible flash with the largest score (first on ties), None if none."""
    eligible = arr.AdjOpFlashPreselection & (arr.AdjOpFlashPlane == 0) & (arr.AdjOpFlashPur > 0)
    return ak.argmax(ak.where(eligible, score, -np.inf), axis=1, keepdims=True), ak.sum(eligible, axis=1)


def take(arr: ak.Array, idx: ak.Array, key: str) -> np.ndarray:
    return ak.to_numpy(ak.fill_none(ak.firsts(arr[f"AdjOpFlash{key}"][idx]), np.nan)).astype(float)


def event_table(arr: ak.Array, anode_x: float) -> pd.DataFrame:
    i_pe, n_elig = pick(arr, arr.AdjOpFlashPE)
    i_sig, _ = pick(arr, arr.AdjOpFlashPE * arr.AdjOpFlashPur)
    df = pd.DataFrame({
        "event_id": np.arange(len(arr)),
        "e_true": ak.to_numpy(arr.SignalParticleE),
        "drift": anode_x - ak.to_numpy(arr.SignalParticleX),
        "tpc_time": ak.to_numpy(arr.Time),
        "n_eligible": ak.to_numpy(n_elig),
        "matched_correctly": ak.to_numpy(arr.MatchedOpFlashCorrectly),
        "matched_pe": ak.to_numpy(arr.MatchedOpFlashPE),
        "matched_time": ak.to_numpy(arr.MatchedOpFlashTime),
    })
    df["has_target"] = df["n_eligible"] > 0
    sig_pe_all = arr.AdjOpFlashPE * arr.AdjOpFlashPur
    plane0 = arr.AdjOpFlashPlane == 0
    df["sig_pe_adjacent"] = ak.to_numpy(ak.sum(ak.where(plane0, sig_pe_all, 0.), axis=1))
    for tag, idx in (("pe", i_pe), ("sig", i_sig)):
        for key in ("PE", "Pur", "Time", "NHits", "RecoY", "RecoZ"):
            df[f"{tag}_{key.lower()}"] = take(arr, idx, key)
        df[f"{tag}_index"] = ak.to_numpy(ak.fill_none(ak.firsts(idx), -1))
        df[f"{tag}_sig_pe"] = df[f"{tag}_pe"] * df[f"{tag}_pur"]
        df[f"{tag}_bkg_pe"] = df[f"{tag}_pe"] * (1 - df[f"{tag}_pur"])
        df[f"{tag}_dt"] = df["tpc_time"] - df[f"{tag}_time"]
    same = (df["pe_pe"] == df["sig_pe"]) & (df["pe_time"] == df["sig_time"])
    df["differ"] = df["has_target"] & ~same
    return df


def validate(df: pd.DataFrame) -> list[str]:
    t = df[df["has_target"]]
    ok_flag = (df["has_target"] == df["matched_correctly"].astype(bool)).mean()
    ok_flash = ((t["pe_pe"] == t["matched_pe"]) & (t["pe_time"] == t["matched_time"])).mean()
    return [f"has_target == MatchedOpFlashCorrectly: {ok_flag:.6f} of events",
            f"offline 'pe' target == MatchedOpFlash (PE and time): {ok_flash:.6f} of target events"]


def summary(df: pd.DataFrame) -> list[str]:
    t, d = df[df["has_target"]], df[df["differ"]]
    k, n = len(d), len(t)
    p, lo, hi = wilson(k, n)
    lines = [f"events (largest-charge cluster): {len(df)}",
             f"events with a target: {n} ({n / len(df):.4f})",
             f"targets differ: {k} / {n} = {p:.4f} [{lo:.4f}, {hi:.4f}]",
             f"eligible flashes per target event: mean {t['n_eligible'].mean():.2f}, "
             f">1 in {(t['n_eligible'] > 1).mean():.4f}",
             "",
             "Over all target events (mean):              pe        sig_pe"]
    for col, lab in (("pe", "total PE"), ("sig_pe", "signal PE"), ("bkg_pe", "background PE"),
                     ("pur", "purity"), ("nhits", "NHits")):
        lines.append(f"  {lab:<40s} {t[f'pe_{col}'].mean():9.2f} {t[f'sig_{col}'].mean():9.2f}")
    cap_pe = t["pe_sig_pe"].sum() / t["sig_pe_adjacent"].sum()
    cap_sig = t["sig_sig_pe"].sum() / t["sig_pe_adjacent"].sum()
    lines.append(f"  {'signal PE / plane-0 adjacent signal PE':<40s} {cap_pe:9.4f} {cap_sig:9.4f}")
    lines += ["", "Events where the targets differ (mean, median):"]
    for col, lab in (("pe", "total PE"), ("sig_pe", "signal PE"), ("bkg_pe", "background PE"),
                     ("pur", "purity"), ("nhits", "NHits")):
        lines.append(f"  {lab:<16s} pe: {d[f'pe_{col}'].mean():8.2f} {d[f'pe_{col}'].median():8.2f}"
                     f"   sig_pe: {d[f'sig_{col}'].mean():8.2f} {d[f'sig_{col}'].median():8.2f}")
    dt = (d["sig_time"] - d["pe_time"]).abs()
    lines += [f"  |t_sig - t_pe| [us]: median {dt.median():.3f}, 90% quantile {dt.quantile(0.9):.3f}, "
              f"> 1 us in {(dt > 1).mean():.3f}",
              f"  signal PE ratio pe/sig_pe target: median {(d['pe_sig_pe'] / d['sig_sig_pe']).median():.3f}",
              f"  pe target purity < 0.5 in {(d['pe_pur'] < 0.5).mean():.3f} of them"]
    return lines


def plots(df: pd.DataFrame, pdf: PdfPages, out: Path):
    t, d = df[df["has_target"]], df[df["differ"]]
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    for ax, var, bins, lab in ((axes[0, 0], "e_true", np.linspace(0, 30, 16), "true neutrino energy [MeV]"),
                               (axes[0, 1], "drift", np.linspace(0, 650, 14), "drift distance [cm]")):
        f, lo, hi = binned_fraction(t[var].to_numpy(), t["differ"].to_numpy(), bins)
        ax.errorbar(0.5 * (bins[1:] + bins[:-1]), f, yerr=[f - lo, hi - f], fmt="o", color=C_SIG)
        style(ax, lab, "fraction of target events where targets differ")
    ax = axes[1, 0]
    bins = np.linspace(0, 1, 26)
    ax.hist(d["pe_pur"], bins, histtype="step", color=C_PE, lw=1.6, label="max-PE target")
    ax.hist(d["sig_pur"], bins, histtype="step", color=C_SIG, lw=1.6, label="max-signal-PE target")
    style(ax, "flash purity", "events (targets differ)")
    ax.legend()
    ax = axes[1, 1]
    bins = np.logspace(0, 3.5, 36)
    ax.hist(d["pe_sig_pe"], bins, histtype="step", color=C_PE, lw=1.6, label="max-PE target")
    ax.hist(d["sig_sig_pe"], bins, histtype="step", color=C_SIG, lw=1.6, label="max-signal-PE target")
    ax.set_xscale("log")
    style(ax, "signal PE of the target", "events (targets differ)")
    ax.legend()
    fig.tight_layout()
    pdf.savefig(fig)
    fig.savefig(out / "target_flash_overview.pdf")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
    ax = axes[0]
    ax.hist(d["sig_time"] - d["pe_time"], np.linspace(-10, 10, 81), histtype="step", color="k", lw=1.4)
    ax.set_yscale("log")
    style(ax, "t(max-signal-PE) - t(max-PE) [us]", "events (targets differ)")
    ax = axes[1]
    bins = np.linspace(0, 650, 14)
    m = binned_mean(t["drift"].to_numpy(), (t["sig_sig_pe"] - t["pe_sig_pe"]).to_numpy(), bins)
    ax.plot(0.5 * (bins[1:] + bins[:-1]), m, "o", color=C_SIG)
    style(ax, "drift distance [cm]", "mean signal-PE gain of the new target")
    fig.tight_layout()
    pdf.savefig(fig)
    fig.savefig(out / "target_flash_time_gain.pdf")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", type=Path, default=DEFAULT_SAMPLE)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    arr, anode_x = load(args.sample)
    df = event_table(arr, anode_x)
    df.to_csv(args.out / "target_flash_events.csv", index=False)
    lines = [f"Sample: {args.sample.name}", ""] + validate(df) + [""] + summary(df)
    (args.out / "target_flash_summary.txt").write_text("\n".join(lines) + "\n")
    with PdfPages(args.out / "target_flash_study.pdf") as pdf:
        plots(df, pdf, args.out)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
