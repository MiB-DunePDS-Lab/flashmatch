"""Flash-level study of the minimum number of optical hits per flash (DUNE VD).

Reads only SolarNuAnaMerged.root of each sample.  Population: the largest-charge
TPC cluster of every event (consecutive runs of equal `Event`, as
take_max_charge_indices in Utils.hpp), so the event index equals `event_id` of
the fm_maker event_tree.  Identical flashes (stored twice by SolarNuAna) are removed, see DEDUP_KEYS.

SolarNuAna stores every adjacent flash (NHits >= 1) whatever its
AdjOpFlashMinNHitCut; the cut only enters AdjOpFlashPreselection.  An offline
cut NHits >= N on top of the preselection therefore emulates a production with
cut N, for any N >= the production cut.

For each sample and each N it computes, per event:
  * flashes per event: all, NHits >= N, preselected with NHits >= N, split into
    signal (purity > 0) and background;
  * signal-flash coverage at three stages:
      (a) some signal flash (any NHits),
      (b) some signal flash with NHits >= N,
      (c) some preselected signal flash with NHits >= N  (= candidates of fm_maker,
          up to flashes with NaN likelihood);
  * properties of the signal flashes (max NHits, PE, purity, multiplicity).

Usage (from the repository root, ~/CERN/env active):
    python studies/nhit/nhit_flash_study.py
    python studies/nhit/nhit_flash_study.py --samples configs/a.json configs/b.json --out DIR
"""

from __future__ import annotations

import argparse
import json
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
DEFAULT_SAMPLES = [
    REPO / "configs/vd_nuecc_with_bkg_3hits_half_stat.json",
    REPO / "configs/vd_nuecc_with_bkg.json",
]
DEFAULT_OUT = Path("/Users/federico/PhD/LowEnergy/flashmatch/data/vd_testing_MLL_FM/nhit_study")
N_VALUES = [3, 4, 5, 6, 8, 10]
N_BOOTSTRAP = 500
SEED = 12345

BRANCHES = [
    "Event", "Charge", "TPC",
    "SignalParticleE", "SignalParticleX", "SignalParticleY", "SignalParticleZ",
    "AdjOpFlashTime", "AdjOpFlashPE", "AdjOpFlashNHits", "AdjOpFlashPur",
    "AdjOpFlashRecoY", "AdjOpFlashRecoZ", "AdjOpFlashNegativeLL",
    "AdjOpFlashPreselection",
]
# SolarNuAna stores every adjacent flash twice (the optical-flash block runs twice when
# GenerateAdjOpFlash is true). Duplicates are identified by the physical flash
# properties only: AdjOpFlashNegativeLL is only computed for preselected flashes, and the
# non-preselected ones carry a stale value (the last NLL computed for that cluster), so
# using it as a key (as fm_maker does) leaves duplicate non-preselected flashes behind.
# For preselected flashes (fm_maker candidates) both keys give the same result.
DEDUP_KEYS = ["AdjOpFlashTime", "AdjOpFlashPE", "AdjOpFlashNHits", "AdjOpFlashPur",
              "AdjOpFlashRecoY", "AdjOpFlashRecoZ"]

# Ordinal blue ramp for N (light -> dark), orange for the productions.
N_COLORS = dict(zip(N_VALUES, ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"]))
SAMPLE_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#6a4ce2"]
STAGE_STYLE = {"a": ("(a) any signal flash", ":"),
               "b": ("(b) signal flash, NHits $\\geq$ N", "--"),
               "c": ("(c) + preselection (candidates)", "-")}


# -----------------------------------------------------------------------------
# Statistics
# -----------------------------------------------------------------------------

def wilson(k: np.ndarray | float, n: np.ndarray | float, z: float = 1.0):
    """Central value and 68% Wilson interval of a binomial fraction."""
    k = np.asarray(k, dtype=float)
    n = np.asarray(n, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = k / n
        denom = 1 + z**2 / n
        centre = (p + z**2 / (2 * n)) / denom
        half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
    return p, centre - half, centre + half


def paired_bootstrap(x: np.ndarray, y: np.ndarray, rng: np.random.Generator) -> tuple[float, float]:
    """Mean of x - y and its bootstrap standard deviation (events resampled)."""
    d = np.asarray(x, float) - np.asarray(y, float)
    idx = rng.integers(0, len(d), size=(N_BOOTSTRAP, len(d)))
    return float(d.mean()), float(d[idx].mean(axis=1).std())


# -----------------------------------------------------------------------------
# Loading
# -----------------------------------------------------------------------------

def max_charge_indices(events: np.ndarray, charges: np.ndarray) -> np.ndarray:
    """Same logic as take_max_charge_indices (Utils.hpp): consecutive equal Event."""
    starts = np.flatnonzero(np.r_[True, events[1:] != events[:-1]])
    ends = np.r_[starts[1:], len(events)]
    return np.array([s + int(np.argmax(charges[s:e])) for s, e in zip(starts, ends)])


def load_sample(sample_json: Path) -> dict:
    cfg = json.loads(sample_json.read_text())
    ana_file = Path(cfg["input_dir"]) / "SolarNuAnaMerged.root"
    with uproot.open(ana_file) as f:
        prod_cut = int(f["solarnuana/ConfigTree"]["AdjOpFlashMinNHitCut"].array(entry_stop=1)[0])
        n_truth = f["solarnuana/MCTruthTree"].num_entries
        tree = f["solarnuana/SolarNuAnaTree"]
        scalars = tree.arrays(["Event", "Charge"], library="np")
        idx = max_charge_indices(scalars["Event"], scalars["Charge"])
        arr = tree.arrays(BRANCHES)[idx]

    # Remove identical flashes within an event (keep the first, as fm_maker).
    flashes = ak.zip({k: arr[k] for k in DEDUP_KEYS + ["AdjOpFlashPreselection"]})
    keep = []
    for ev in ak.to_list(ak.zip({k: arr[k] for k in DEDUP_KEYS})):
        seen, mask = set(), []
        for fl in ev:
            key = tuple(fl.values())
            mask.append(key not in seen)
            seen.add(key)
        keep.append(mask)
    flashes = flashes[ak.Array(keep)]

    with open(sample_json) as handle:
        geom = json.loads((sample_json.parent / f"{json.load(handle)['geom_identifier']}.json").read_text())
    anode_x = float(geom["anode_x"])
    events = pd.DataFrame({
        "event_id": np.arange(len(idx)),
        "e_true": ak.to_numpy(arr["SignalParticleE"]),
        "x_true": ak.to_numpy(arr["SignalParticleX"]),
        "y_true": ak.to_numpy(arr["SignalParticleY"]),
        "z_true": ak.to_numpy(arr["SignalParticleZ"]),
        "drift": anode_x - ak.to_numpy(arr["SignalParticleX"]),
        "charge": ak.to_numpy(arr["Charge"]),
    })
    name = sample_json.stem.replace("vd_nuecc_", "")
    return {"name": name, "label": f"{name} (prod. cut {prod_cut})", "prod_cut": prod_cut,
            "n_truth": n_truth, "events": events, "flashes": flashes, "dir": Path(cfg["input_dir"])}


# -----------------------------------------------------------------------------
# Per-event quantities
# -----------------------------------------------------------------------------

def per_event_table(sample: dict) -> pd.DataFrame:
    fl = sample["flashes"]
    nh, pur, pe, pre = fl.AdjOpFlashNHits, fl.AdjOpFlashPur, fl.AdjOpFlashPE, fl.AdjOpFlashPreselection
    sig = pur > 0
    df = sample["events"].copy()
    df["n_flash_all"] = ak.to_numpy(ak.num(nh))
    df["n_sig_all"] = ak.to_numpy(ak.sum(sig, axis=1))
    df["has_sig_a"] = df["n_sig_all"] > 0
    df["max_sig_nhits"] = ak.to_numpy(ak.fill_none(ak.max(nh[sig], axis=1), 0))
    df["max_sig_presel_nhits"] = ak.to_numpy(ak.fill_none(ak.max(nh[sig & pre], axis=1), 0))
    best = ak.argmax(pur, axis=1, keepdims=True)
    df["best_sig_purity"] = np.where(df["has_sig_a"], ak.to_numpy(ak.fill_none(ak.flatten(pur[best]), 0)), np.nan)
    df["best_sig_nhits"] = np.where(df["has_sig_a"], ak.to_numpy(ak.fill_none(ak.flatten(nh[best]), 0)), np.nan)
    df["best_sig_pe"] = np.where(df["has_sig_a"], ak.to_numpy(ak.fill_none(ak.flatten(pe[best]), 0)), np.nan)
    for n in N_VALUES:
        cut = nh >= n
        df[f"n_flash_N{n}"] = ak.to_numpy(ak.sum(cut, axis=1))
        df[f"has_sig_b_N{n}"] = ak.to_numpy(ak.any(sig & cut, axis=1))
        if n >= sample["prod_cut"]:
            cand = cut & pre
            df[f"n_cand_N{n}"] = ak.to_numpy(ak.sum(cand, axis=1))
            df[f"n_cand_sig_N{n}"] = ak.to_numpy(ak.sum(cand & sig, axis=1))
            df[f"n_cand_bkg_N{n}"] = df[f"n_cand_N{n}"] - df[f"n_cand_sig_N{n}"]
            df[f"has_sig_c_N{n}"] = df[f"n_cand_sig_N{n}"] > 0
    return df


def summary_rows(sample: dict, df: pd.DataFrame, rng: np.random.Generator) -> list[dict]:
    rows = []
    n_ev = len(df)
    ref = 6 if 6 >= sample["prod_cut"] else None
    for n in N_VALUES:
        row = {"sample": sample["name"], "prod_cut": sample["prod_cut"], "N": n, "n_events": n_ev,
               "n_mctruth": sample["n_truth"],
               "mean_flash_all": df["n_flash_all"].mean(),
               "mean_flash_nhits_geN": df[f"n_flash_N{n}"].mean()}
        for stage, col in [("a", "has_sig_a"), ("b", f"has_sig_b_N{n}"), ("c", f"has_sig_c_N{n}")]:
            if col not in df:
                continue
            p, lo, hi = wilson(df[col].sum(), n_ev)
            row.update({f"cov_{stage}": p, f"cov_{stage}_lo": lo, f"cov_{stage}_hi": hi})
        if f"n_cand_N{n}" in df:
            row.update({
                "mean_cand": df[f"n_cand_N{n}"].mean(),
                "mean_cand_sig": df[f"n_cand_sig_N{n}"].mean(),
                "mean_cand_bkg": df[f"n_cand_bkg_N{n}"].mean(),
                "frac_no_cand": (df[f"n_cand_N{n}"] == 0).mean(),
            })
            if ref is not None and n != ref:
                d, e = paired_bootstrap(df[f"has_sig_c_N{n}"], df[f"has_sig_c_N{ref}"], rng)
                row.update({"dcov_c_vs_N6": d, "dcov_c_vs_N6_err": e})
                d, e = paired_bootstrap(df[f"n_cand_N{n}"], df[f"n_cand_N{ref}"], rng)
                row.update({"dmean_cand_vs_N6": d, "dmean_cand_vs_N6_err": e})
        rows.append(row)
    return rows


def flash_signal_fraction(sample: dict, max_nhits: int = 40) -> pd.DataFrame:
    fl = sample["flashes"]
    nh = ak.to_numpy(ak.flatten(fl.AdjOpFlashNHits))
    sig = ak.to_numpy(ak.flatten(fl.AdjOpFlashPur)) > 0
    pre = ak.to_numpy(ak.flatten(fl.AdjOpFlashPreselection))
    nh_c = np.minimum(nh, max_nhits)
    out = []
    for v in range(1, max_nhits + 1):
        m = nh_c == v
        out.append({"nhits": v, "n_flash": m.sum(), "n_sig": (m & sig).sum(),
                    "n_presel": (m & pre).sum(), "n_presel_sig": (m & pre & sig).sum()})
    t = pd.DataFrame(out)
    t["n_flash_per_event"] = t["n_flash"] / len(sample["events"])
    return t


# -----------------------------------------------------------------------------
# Plots
# -----------------------------------------------------------------------------

def style(ax, xlabel, ylabel, title=None):
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.25, linewidth=0.6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def plot_coverage_vs_n(summary: pd.DataFrame, samples: list[dict]):
    fig, ax = plt.subplots(figsize=(7, 4.6))
    for i, s in enumerate(samples):
        t = summary[summary["sample"] == s["name"]]
        for stage, (lab, ls) in STAGE_STYLE.items():
            col = f"cov_{stage}"
            tt = t.dropna(subset=[col])
            if tt.empty:
                continue
            ax.errorbar(tt["N"] + 0.06 * i, tt[col], yerr=[tt[col] - tt[col + "_lo"], tt[col + "_hi"] - tt[col]],
                        color=SAMPLE_COLORS[i], ls=ls, marker="o", ms=4, lw=1.6, capsize=2,
                        label=f"{s['label']}: {lab}")
    style(ax, "minimum NHits per flash, N", "fraction of events", "Events with a signal flash (purity > 0)")
    ax.legend(fontsize=7, frameon=False)
    return fig


def plot_candidates_vs_n(summary: pd.DataFrame, samples: list[dict]):
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8))
    for i, s in enumerate(samples):
        t = summary[summary["sample"] == s["name"]].dropna(subset=["mean_cand"])
        for ax, col, ttl in zip(axes, ["mean_cand", "mean_cand_bkg", "mean_cand_sig"],
                                ["all candidates", "background candidates (purity = 0)", "signal candidates (purity > 0)"]):
            ax.plot(t["N"], t[col], marker="o", ms=5, lw=2, color=SAMPLE_COLORS[i], label=s["label"])
            style(ax, "minimum NHits per flash, N", "mean per event", ttl)
    axes[0].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    return fig


def plot_flash_composition(fractions: dict[str, pd.DataFrame], samples: list[dict]):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    for i, s in enumerate(samples):
        t = fractions[s["name"]]
        axes[0].step(t["nhits"], t["n_flash_per_event"], where="mid", color=SAMPLE_COLORS[i], lw=1.6, label=s["label"])
        p, lo, hi = wilson(t["n_sig"], t["n_flash"])
        axes[1].errorbar(t["nhits"] + 0.1 * i, p, yerr=[p - lo, hi - p], color=SAMPLE_COLORS[i], marker="o", ms=3,
                         lw=0, elinewidth=1, label=s["label"])
    axes[0].set_yscale("log")
    style(axes[0], "flash NHits (last bin: overflow)", "flashes per event", "Adjacent flashes of the max-charge cluster")
    axes[1].set_yscale("log")
    style(axes[1], "flash NHits (last bin: overflow)", "fraction with purity > 0", "Signal fraction of the flashes")
    for ax in axes:
        ax.axvline(5.5, color="#9c9c9c", lw=0.8, ls="--")
        ax.axvline(2.5, color="#9c9c9c", lw=0.8, ls=":")
    axes[0].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    return fig


def plot_signal_properties(tables: dict[str, pd.DataFrame], samples: list[dict]):
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    for i, s in enumerate(samples):
        df = tables[s["name"]]
        n = len(df)
        kw = dict(histtype="step", lw=1.6, color=SAMPLE_COLORS[i], label=s["label"])
        bins = np.arange(0.5, 41.5, 1)
        # cumulative coverage vs N from the max signal NHits: fraction with max >= N
        v = np.arange(1, 41)
        cov_b = [(df["max_sig_nhits"] >= k).mean() for k in v]
        axes[0, 0].plot(v, cov_b, color=SAMPLE_COLORS[i], lw=1.8, ls="--", label=f"{s['label']}: (b)")
        cov_c = [(df["max_sig_presel_nhits"] >= k).mean() if k >= s["prod_cut"] else np.nan for k in v]
        axes[0, 0].plot(v, cov_c, color=SAMPLE_COLORS[i], lw=1.8, label=f"{s['label']}: (c)")
        sig = df[df["has_sig_a"]]
        axes[0, 1].hist(np.minimum(sig["max_sig_nhits"], 40), bins=bins, weights=np.full(len(sig), 1 / n), **kw)
        axes[1, 0].hist(np.minimum(df["n_sig_all"], 15), bins=np.arange(-0.5, 16.5, 1), weights=np.full(n, 1 / n), **kw)
        axes[1, 1].hist(sig["best_sig_purity"], bins=np.linspace(0, 1, 26), weights=np.full(len(sig), 1 / n), **kw)
    style(axes[0, 0], "minimum NHits per flash, N", "fraction of events",
          "Coverage vs N from the largest signal flash")
    style(axes[0, 1], "NHits of the largest signal flash (overflow at 40)", "fraction of events",
          "Events with a signal flash")
    axes[0, 1].axvline(5.5, color="#9c9c9c", lw=0.8, ls="--")
    axes[0, 1].axvline(2.5, color="#9c9c9c", lw=0.8, ls=":")
    style(axes[1, 0], "signal flashes per event (all NHits, overflow at 15)", "fraction of events",
          "Signal-flash multiplicity")
    axes[1, 0].set_yscale("log")
    style(axes[1, 1], "purity of the purest signal flash", "fraction of events", "Signal-flash purity")
    for ax in axes.flat:
        ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    return fig


VARIABLES = {
    "e_true": ("true neutrino energy [MeV]", np.linspace(0, 40, 17)),
    "drift": ("true drift distance [cm]", np.linspace(0, 650, 14)),
    "y_true": ("true y [cm]", np.linspace(-750, 750, 16)),
    "z_true": ("true z [cm]", np.linspace(0, 2100, 15)),
}


def binned_fraction(x: np.ndarray, flag: np.ndarray, bins: np.ndarray):
    k, _ = np.histogram(x, bins, weights=flag.astype(float))
    n, _ = np.histogram(x, bins)
    return wilson(k, n)


def binned_mean(x: np.ndarray, y: np.ndarray, bins: np.ndarray):
    s, _ = np.histogram(x, bins, weights=y)
    n, _ = np.histogram(x, bins)
    with np.errstate(invalid="ignore", divide="ignore"):
        return s / n


def plot_vs_variables(tables: dict[str, pd.DataFrame], samples: list[dict]):
    """Coverage (c) and candidates per event vs truth variables: all N on the
    lowest-cut sample, plus the other samples at their production cut."""
    base = min(samples, key=lambda s: s["prod_cut"])
    figs = []
    for col, (xlabel, bins) in VARIABLES.items():
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        centres = 0.5 * (bins[1:] + bins[:-1])
        df = tables[base["name"]]
        for n in N_VALUES:
            if f"has_sig_c_N{n}" not in df:
                continue
            p, lo, hi = binned_fraction(df[col].to_numpy(), df[f"has_sig_c_N{n}"].to_numpy(), bins)
            axes[0].errorbar(centres, p, yerr=[p - lo, hi - p], color=N_COLORS[n], marker="o", ms=3, lw=1.4,
                             capsize=2, label=f"{base['name']}, N = {n}")
            axes[1].plot(centres, binned_mean(df[col].to_numpy(), df[f"n_cand_N{n}"].to_numpy(), bins),
                         color=N_COLORS[n], marker="o", ms=3, lw=1.4, label=f"{base['name']}, N = {n}")
        p, lo, hi = binned_fraction(df[col].to_numpy(), df["has_sig_a"].to_numpy(), bins)
        axes[0].plot(centres, p, color="#9c9c9c", ls=":", lw=1.4, label=f"{base['name']}, (a) any signal flash")
        for i, s in enumerate(samples):
            if s is base:
                continue
            d = tables[s["name"]]
            n = s["prod_cut"]
            p, lo, hi = binned_fraction(d[col].to_numpy(), d[f"has_sig_c_N{n}"].to_numpy(), bins)
            axes[0].errorbar(centres, p, yerr=[p - lo, hi - p], color="#f47230", marker="s", ms=4, lw=0,
                             elinewidth=1, capsize=2, label=f"{s['name']} production, N = {n}")
            axes[1].plot(centres, binned_mean(d[col].to_numpy(), d[f"n_cand_N{n}"].to_numpy(), bins),
                         color="#f47230", marker="s", ms=4, lw=0, label=f"{s['name']} production, N = {n}")
        style(axes[0], xlabel, "fraction of events", "(c) events with a signal candidate flash")
        style(axes[1], xlabel, "mean candidates per event", "Candidate flashes per event")
        axes[0].legend(fontsize=6.5, frameon=False)
        fig.tight_layout()
        figs.append((col, fig))
    return figs


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------

def write_text_summary(path: Path, summary: pd.DataFrame, samples: list[dict]):
    with path.open("w") as h:
        h.write("Flash-level study of the minimum NHits per flash\n")
        h.write("Population: largest-charge cluster of every event with a TPC cluster.\n")
        h.write("(a) any signal flash  (b) signal flash with NHits>=N  (c) (b) + preselection = fm_maker candidates\n")
        h.write("Errors: 68% Wilson intervals; differences vs N=6: paired bootstrap on the same events.\n\n")
        for s in samples:
            t = summary[summary["sample"] == s["name"]]
            n_ev = int(t["n_events"].iloc[0])
            h.write(f"== {s['label']}: {n_ev} events with a cluster / {s['n_truth']} MCTruth entries "
                    f"({n_ev / s['n_truth']:.3f})\n")
            h.write(f"{'N':>3} {'cov(a)':>7} {'cov(b)':>7} {'cov(c)':>18} {'dcov(c) vs N6':>18} "
                    f"{'<cand>':>7} {'<sig>':>6} {'<bkg>':>7} {'no cand':>8} {'d<cand> vs N6':>16}\n")
            for _, r in t.iterrows():
                cov_c = (f"{r['cov_c']:.4f} [{r['cov_c_lo']:.4f},{r['cov_c_hi']:.4f}]"
                         if pd.notna(r.get("cov_c")) else "-")
                dcov = (f"{r['dcov_c_vs_N6']:+.4f} +- {r['dcov_c_vs_N6_err']:.4f}"
                        if pd.notna(r.get("dcov_c_vs_N6")) else "-")
                dcand = (f"{r['dmean_cand_vs_N6']:+.2f} +- {r['dmean_cand_vs_N6_err']:.2f}"
                         if pd.notna(r.get("dmean_cand_vs_N6")) else "-")
                cand = (f"{r['mean_cand']:7.2f} {r['mean_cand_sig']:6.3f} {r['mean_cand_bkg']:7.2f} "
                        f"{r['frac_no_cand']:8.4f}" if pd.notna(r.get("mean_cand")) else f"{'-':>7} {'-':>6} {'-':>7} {'-':>8}")
                h.write(f"{int(r['N']):>3} {r['cov_a']:7.4f} {r['cov_b']:7.4f} {cov_c:>18} {dcov:>18} {cand} {dcand:>16}\n")
            h.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--samples", nargs="+", type=Path, default=DEFAULT_SAMPLES)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    samples, tables, fractions, rows = [], {}, {}, []
    for sj in args.samples:
        s = load_sample(sj.resolve())
        print(f"{s['name']}: {len(s['events'])} events, production cut {s['prod_cut']}")
        samples.append(s)
        tables[s["name"]] = per_event_table(s)
        fractions[s["name"]] = flash_signal_fraction(s)
        rows += summary_rows(s, tables[s["name"]], rng)
    summary = pd.DataFrame(rows)

    summary.to_csv(args.out / "nhit_flash_study_summary.csv", index=False)
    write_text_summary(args.out / "nhit_flash_study_summary.txt", summary, samples)
    with uproot.recreate(args.out / "nhit_flash_study.root") as f:
        for s in samples:
            t = tables[s["name"]]
            f[f"events_{s['name']}"] = {c: t[c].to_numpy().astype(np.float64 if t[c].dtype.kind == "f" else np.int32)
                                        for c in t.columns}
            fr = fractions[s["name"]]
            f[f"flash_nhits_{s['name']}"] = {c: fr[c].to_numpy() for c in fr.columns}

    figures = [("coverage_vs_n", plot_coverage_vs_n(summary, samples)),
               ("candidates_vs_n", plot_candidates_vs_n(summary, samples)),
               ("flash_composition", plot_flash_composition(fractions, samples)),
               ("signal_flash_properties", plot_signal_properties(tables, samples))]
    figures += [(f"vs_{c}", fig) for c, fig in plot_vs_variables(tables, samples)]
    with PdfPages(args.out / "nhit_flash_study.pdf") as pdf:
        for name, fig in figures:
            pdf.savefig(fig)
            fig.savefig(args.out / f"nhit_flash_study_{name}.png", dpi=150)
            fig.savefig(args.out / f"nhit_flash_study_{name}.pdf")
            plt.close(fig)
    print((args.out / "nhit_flash_study_summary.txt").read_text())


if __name__ == "__main__":
    main()
