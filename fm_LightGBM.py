"""Train and evaluate the flash-matching LightGBM ranker.

The script deliberately separates three samples:

* training: fit the trees;
* validation: early stopping and model choices;
* test: quote the final matching performance and make thesis plots.

Most thesis-ready quantities are saved as ROOT objects. SHAP beeswarm and tree
diagrams are saved as PDF because those visualisations are more naturally
produced by the native Python packages.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import lightgbm as lgb
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import ROOT
import shap
import uproot

ROOT.gROOT.SetBatch(True)


# -----------------------------------------------------------------------------
# Analysis configuration
# -----------------------------------------------------------------------------

RANDOM_SEED = 571
TRAIN_FRACTION = 0.70
VALIDATION_FRACTION = 0.15
TEST_FRACTION = 0.15

NUM_BOOST_ROUND = 2000
EARLY_STOPPING_ROUNDS = 50
NUM_LEAVES = 15
LEARNING_RATE = 0.05
MIN_DATA_IN_LEAF = 400
FEATURE_FRACTION = 0.8
BAGGING_FRACTION = 0.8
BAGGING_FREQ = 1
LAMBDA_L2 = 1.0

LABEL_GAIN = [0, 2, 3]

MAX_TOP_K = 10
MAX_SHAP_ROWS = 6000
MAX_SHAP_EVENTS = 500
N_SHAP_FEATURES = 12
N_SHAP_DEPENDENCE = 4

FEATURES = [
    "nll",
    "nll_weighted",
    "reco_term_mean", "reco_term_std", "reco_term_max", "reco_term_min",
    "noreco_term_mean", "noreco_term_std", "noreco_term_max", "noreco_term_min",
    "exp_ph_sum", "nhit_expected",
    "time_diff",
    "exp_reco_ratio",
    "nhits_expnhits_ratio",
    "exp_close_totalpe_ratio",
    "close_nhits_exp_ratio",
    "exp_near_totalpe_ratio",
    "charge", "max_charge",
    "y_reco", "z_reco",
    "charge_nhits",
    "total_pe", "max_pe",
    "totalpe_nhits_ratio",
    "nhits", "flash_reco_y", "flash_reco_z",
    "n_close_flashes",
    "close_totalpe",
    "close_nhits",
    "dt_nearest_flash",
    "abs_dt_nearest_flash",
    "n_near_flashes",
    "near_totalpe",
    "near_nhits",
    "e_reco",
    "flash_cluster_dist",
    "nll_rank",
    "total_pe_rank",
    "nhits_rank",
    "close_totalpe_rank",
    "close_nhits_rank",
    "abs_dt_nearest_flash_rank",
    "cos_sim", "l1_dist", "exp_reco_ratio_weighted", "exp_ph_w",
    "nll_delta_best", "nll_zscore", "nll_best_second_gap",
]


def set_python_plot_style() -> None:
    """Use a restrained serif style compatible with ROOT font 132 plots."""
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "STIX Two Text", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 13,
        "axes.labelsize": 15,
        "axes.titlesize": 15,
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
        "legend.fontsize": 12,
        "axes.linewidth": 1.2,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def best_second_gap(values: pd.Series) -> float:
    ordered = np.sort(values.to_numpy(dtype=float))
    return 0.0 if len(ordered) < 2 else float(ordered[1] - ordered[0])


def add_relative_features(df: pd.DataFrame) -> pd.DataFrame:
    """Add quantities defined relative to the candidates in the same event."""
    df = df.copy()
    g = df.groupby("event_id", sort=False, group_keys=False)

    df["nll_rank"] = g["nll_weighted"].rank(ascending=True, method="first")
    df["total_pe_rank"] = g["total_pe"].rank(ascending=False, method="first")
    df["nhits_rank"] = g["nhits"].rank(ascending=False, method="first")
    df["close_totalpe_rank"] = g["close_totalpe"].rank(ascending=False, method="first")
    df["close_nhits_rank"] = g["close_nhits"].rank(ascending=False, method="first")
    df["abs_dt_nearest_flash_rank"] = g["abs_dt_nearest_flash"].rank(
        ascending=True,
        method="first",
    )

    df["nll_delta_best"] = (
        df["nll_weighted"] - g["nll_weighted"].transform("min")
    )

    nll_mean = g["nll_weighted"].transform("mean")
    nll_std = g["nll_weighted"].transform("std").replace(0.0, 1.0).fillna(1.0)
    df["nll_zscore"] = (df["nll_weighted"] - nll_mean) / nll_std

    gap_by_event = g["nll_weighted"].apply(best_second_gap)
    df["nll_best_second_gap"] = df["event_id"].map(gap_by_event)
    return df


def truth_split_keys(events: pd.DataFrame, seed: int = RANDOM_SEED) -> np.ndarray:
    """Uniform [0, 1) key per event from its rounded true energy and position.

    The same simulated event gets the same key in every sample, so samples that
    share events also share their train/validation/test assignment.
    """
    keys = np.empty(len(events))
    for i, (e, x, y, z) in enumerate(events[["e_true", "x_true", "y_true", "z_true"]].to_numpy(float)):
        digest = hashlib.blake2b(f"{seed}:{e:.3f}:{x:.2f}:{y:.2f}:{z:.2f}".encode(), digest_size=8).digest()
        keys[i] = int.from_bytes(digest, "little") / 2.0**64
    return keys


def split_event_ids(
    event_ids: np.ndarray,
    seed: int = RANDOM_SEED,
    keys: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cut event ids into train/validation/test.

    Without ``keys``, a seeded shuffle of the ids, cut by count. With ``keys``
    (one value in [0, 1) per id, see truth_split_keys), each event goes by its key
    and every subset is ordered by key.
    """
    fractions_sum = TRAIN_FRACTION + VALIDATION_FRACTION + TEST_FRACTION
    if not np.isclose(fractions_sum, 1.0):
        raise ValueError(f"Split fractions sum to {fractions_sum}, not 1")

    if keys is not None:
        order = np.argsort(keys, kind="stable")
        ids, k = np.asarray(event_ids)[order], keys[order]
        cut_val, cut_test = TRAIN_FRACTION, TRAIN_FRACTION + VALIDATION_FRACTION
        return ids[k < cut_val], ids[(k >= cut_val) & (k < cut_test)], ids[k >= cut_test]

    events = np.random.default_rng(seed).permutation(np.unique(event_ids))
    n_train = int(len(events) * TRAIN_FRACTION)
    n_val = int(len(events) * VALIDATION_FRACTION)
    return events[:n_train], events[n_train:n_train + n_val], events[n_train + n_val:]


def split_by_event(
    df: pd.DataFrame,
    seed: int = RANDOM_SEED,
    event_ids: np.ndarray | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Shuffle and split complete event groups into train/validation/test.

    ``event_ids`` is the population to split (normally every max-charge cluster
    from event_tree, including those without candidates); by default the
    events present in ``df``.
    """
    if event_ids is None:
        event_ids = df["event_id"].to_numpy()
    train_events, val_events, test_events = split_event_ids(event_ids, seed)

    def take(ids: np.ndarray) -> pd.DataFrame:
        subset = df[df["event_id"].isin(ids)].copy()
        return subset.sort_values("event_id", kind="stable").reset_index(drop=True)

    return take(train_events), take(val_events), take(test_events)


def load_context(config_file: Path | str = "./configs/ana_config.json") -> dict:
    """Resolve sample, geometry and file names from the analysis configuration."""
    config_file = Path(config_file)
    with config_file.open("r", encoding="utf-8") as handle:
        ana_config = json.load(handle)
    config_dir = config_file.parent
    with (config_dir / ana_config["sample_config_file"]).open("r", encoding="utf-8") as handle:
        sample_config = json.load(handle)
    geom_identifier = sample_config["geom_identifier"]
    with (config_dir / f"{geom_identifier}.json").open("r", encoding="utf-8") as handle:
        geometry_config = json.load(handle)

    input_dir = Path(sample_config["input_dir"])
    preselection_suffix = "_preselected" if ana_config["use_preselection"] else ""
    tag = f"{geom_identifier}{preselection_suffix}"
    return {
        "input_dir": input_dir,
        "input_file": input_dir / f"MLL_Features_{tag}.root",
        "tag": tag,
        "geom_identifier": geom_identifier,
        "anode_x": float(geometry_config["anode_x"]),
        "split_key": ana_config.get("split_key", "event_id"),
    }


def load_event_table(input_file: Path, df: pd.DataFrame) -> pd.DataFrame:
    """One row per max-charge cluster (the efficiency denominator).

    Feature files written before event_tree existed fall back to the events
    that have candidates, which overestimates end-to-end efficiencies.
    """
    with uproot.open(input_file) as handle:
        if "event_tree" in handle:
            return handle["event_tree"].arrays(library="pd")
    print("WARNING: no event_tree in the feature file; events without candidates "
          "are missing from all efficiency denominators")
    first = df.groupby("event_id", sort=True).first()
    return pd.DataFrame({
        "event_id": first.index.to_numpy(),
        "x_true": first["x_true"].to_numpy(),
        "e_true": first["e_true"].to_numpy(),
        "n_candidates": df.groupby("event_id", sort=True).size().to_numpy(),
    })


def load_dataset(
    config_file: Path | str = "./configs/ana_config.json",
    seed: int = RANDOM_SEED,
) -> dict:
    """Read features and events, add relative features and split by event.

    Returns a dict with the context (see load_context), the full feature
    dataframe ``df``, the event table ``events``, the candidate dataframes
    ``train_all``, ``validation_all``, ``test_df`` and the event tables
    ``train_events``, ``validation_events``, ``test_events``.
    """
    context = load_context(config_file)
    df = uproot.open(context["input_file"])["feature_tree"].arrays(library="pd")
    events = load_event_table(context["input_file"], df)
    df = add_relative_features(df)
    df = validate_input(df)

    if context["split_key"] not in ("event_id", "truth"):
        raise ValueError(f"split_key must be 'event_id' or 'truth', not {context['split_key']!r}")
    keys = truth_split_keys(events, seed) if context["split_key"] == "truth" else None
    split_ids = split_event_ids(events["event_id"].to_numpy(), seed, keys)
    data = {"context": context, "df": df, "events": events}
    for name, ids in zip(("train", "validation", "test"), split_ids):
        subset = df[df["event_id"].isin(ids)]
        data[f"{name}_all" if name != "test" else "test_df"] = (
            subset.sort_values("event_id", kind="stable").reset_index(drop=True)
        )
        data[f"{name}_events"] = (
            events[events["event_id"].isin(ids)]
            .sort_values("event_id", kind="stable")
            .reset_index(drop=True)
        )
    return data


def keep_rankable_events(df: pd.DataFrame) -> pd.DataFrame:
    """Remove all-zero-label groups, which contain no LambdaRank pairs."""
    has_relevant = df.groupby("event_id")["my_label"].transform("max") > 0
    return df.loc[has_relevant].copy()


def group_sizes(df: pd.DataFrame) -> list[int]:
    """Return query sizes in exactly the order used by the dataframe."""
    return df.groupby("event_id", sort=False).size().astype(int).tolist()


def validate_input(df: pd.DataFrame) -> pd.DataFrame:
    """Check required columns and convert infinities into supported missing values."""
    required = set(FEATURES) | {
        "event_id", "my_label", "x_reco", "x_true", "e_true", "purity",
    }
    missing = sorted(required - set(df.columns))
    if missing:
        raise KeyError("Missing input columns: " + ", ".join(missing))

    df = df.copy()
    df["my_label"] = df["my_label"].astype(int)
    if not set(df["my_label"].unique()).issubset({0, 1, 2}):
        raise ValueError("my_label must contain only 0, 1, or 2")

    n_inf = int(np.isinf(df[FEATURES].to_numpy(dtype=float)).sum())
    if n_inf:
        print(f"Replacing {n_inf} infinite feature values with NaN")
        df[FEATURES] = df[FEATURES].replace([np.inf, -np.inf], np.nan)

    print("Missing feature values (non-zero entries):")
    missing_counts = df[FEATURES].isna().sum()
    print(missing_counts[missing_counts > 0].to_string() or "none")
    return df


def lightgbm_version_tuple() -> tuple[int, int]:
    numbers = re.findall(r"\d+", lgb.__version__)
    return tuple(int(x) for x in numbers[:2]) if len(numbers) >= 2 else (0, 0)


def build_parameters() -> dict:
    params = {
        "objective": "lambdarank",
        "metric": "ndcg",
        "ndcg_eval_at": [1, 3],
        "learning_rate": LEARNING_RATE,
        "num_leaves": NUM_LEAVES,
        "min_data_in_leaf": MIN_DATA_IN_LEAF,
        "feature_fraction": FEATURE_FRACTION,
        "bagging_fraction": BAGGING_FRACTION,
        "bagging_freq": BAGGING_FREQ,
        "lambda_l2": LAMBDA_L2,
        "lambdarank_truncation_level": 4,
        "label_gain": LABEL_GAIN,
        "first_metric_only": True,
        "seed": RANDOM_SEED,
        "feature_fraction_seed": RANDOM_SEED,
        "bagging_seed": RANDOM_SEED,
        "data_random_seed": RANDOM_SEED,
        "verbose": -1,
    }

    # From LightGBM 4.6 onward bagging can preserve complete query groups.
    # On older versions it is safer for a ranking problem to disable row-wise
    # bagging rather than construct some trees from incomplete event groups.
    if lightgbm_version_tuple() >= (4, 6):
        params["bagging_by_query"] = True
    else:
        params["bagging_fraction"] = 1.0
        params["bagging_freq"] = 0
        print("LightGBM < 4.6: disabling bagging (bagging_by_query unavailable)")
    return params


def safe_ratio(numerator: int | float, denominator: int | float) -> float:
    return float(numerator / denominator) if denominator else float("nan")


def make_event_summary(
    test_df: pd.DataFrame,
    geom_identifier: str,
    anode_x: float,
    events: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Build one row per test event with selections from all algorithms.

    With ``events`` (the event table of the same sample), events without any
    candidate flash are included as failures of every method, so end-to-end
    efficiencies are normalised to all signal clusters.
    """
    rows = []
    for event_id, group in test_df.groupby("event_id", sort=False):
        model = group.loc[group["score"].idxmax()]
        max_pe = group.loc[group["total_pe"].idxmax()]
        nll = group.loc[group["nll_weighted"].idxmin()]
        oracle = group.loc[group["purity"].idxmax()]
        first = group.iloc[0]

        x_true = float(first["x_true"])
        drift = abs(x_true) if geom_identifier == "dune10kt" else abs(float(anode_x) - x_true)
        labels = group["my_label"].to_numpy(dtype=int)
        rows.append({
            "event_id": event_id,
            "x_true": x_true,
            "drift": drift,
            "e_true": float(first["e_true"]),
            "n_candidates": len(group),
            "model_any": int(model["my_label"] > 0),
            "maxpe_any": int(max_pe["my_label"] > 0),
            "nll_any": int(nll["my_label"] > 0),
            "oracle_any": int(np.any(labels > 0)),
            "model_target": int(model["my_label"] == 2),
            "maxpe_target": int(max_pe["my_label"] == 2),
            "nll_target": int(nll["my_label"] == 2),
            "oracle_target": int(np.any(labels == 2)),
            "model_absx_residual": abs(float(model["x_reco"])) - abs(x_true),
            "maxpe_absx_residual": abs(float(max_pe["x_reco"])) - abs(x_true),
            "nll_absx_residual": abs(float(nll["x_reco"])) - abs(x_true),
            "oracle_absx_residual": abs(float(oracle["x_reco"])) - abs(x_true),
        })

    if events is not None:
        with_candidates = set(test_df["event_id"].unique())
        for _, event in events.iterrows():
            if event["event_id"] in with_candidates:
                continue
            x_true = float(event["x_true"])
            drift = abs(x_true) if geom_identifier == "dune10kt" else abs(float(anode_x) - x_true)
            row = {
                "event_id": event["event_id"],
                "x_true": x_true,
                "drift": drift,
                "e_true": float(event["e_true"]),
                "n_candidates": 0,
            }
            for method in ("model", "maxpe", "nll", "oracle"):
                row[f"{method}_any"] = 0
                row[f"{method}_target"] = 0
                row[f"{method}_absx_residual"] = np.nan
            rows.append(row)
    return pd.DataFrame(rows)


def compute_topk_recovery(
    test_df: pd.DataFrame,
    max_k: int = MAX_TOP_K,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return end-to-end and conditional signal-flash recovery versus rank."""
    groups = list(test_df.groupby("event_id", sort=False))
    n_events = len(groups)
    n_recoverable = sum((group["my_label"] > 0).any() for _, group in groups)

    ks = np.arange(1, max_k + 1, dtype=float)
    end_to_end = np.zeros(max_k, dtype=float)
    conditional = np.zeros(max_k, dtype=float)
    for _, group in groups:
        ordered_labels = group.sort_values("score", ascending=False)["my_label"].to_numpy()
        recoverable = np.any(ordered_labels > 0)
        for i, k in enumerate(range(1, max_k + 1)):
            recovered = np.any(ordered_labels[:k] > 0)
            end_to_end[i] += recovered
            if recoverable:
                conditional[i] += recovered

    end_to_end /= max(n_events, 1)
    conditional /= max(n_recoverable, 1)
    return ks, end_to_end, conditional


def compute_score_diagnostics(test_df: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return truth margin, top-two margin, and best-positive ranks."""
    truth_margins = []
    top_two_margins = []
    positive_ranks = []
    for _, group in test_df.groupby("event_id", sort=False):
        ordered = group.sort_values("score", ascending=False)
        scores = ordered["score"].to_numpy(dtype=float)
        labels = ordered["my_label"].to_numpy(dtype=int)
        if len(scores) >= 2:
            top_two_margins.append(scores[0] - scores[1])
        if np.any(labels > 0):
            positive_ranks.append(int(np.flatnonzero(labels > 0)[0]) + 1)
        if np.any(labels > 0) and np.any(labels == 0):
            truth_margins.append(scores[labels > 0].max() - scores[labels == 0].max())

    return (
        np.asarray(truth_margins, dtype=float),
        np.asarray(top_two_margins, dtype=float),
        np.asarray(positive_ranks, dtype=float),
    )


def robust_range(values: np.ndarray) -> tuple[float, float]:
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    if len(finite) == 0:
        return -1.0, 1.0
    low, high = np.quantile(finite, [0.005, 0.995])
    if not high > low:
        delta = max(abs(float(low)) * 0.1, 1.0)
        return float(low - delta), float(high + delta)
    padding = 0.05 * (high - low)
    return float(low - padding), float(high + padding)


def write_graph(name: str, title: str, x: np.ndarray, y: np.ndarray) -> ROOT.TGraph:
    x = np.ascontiguousarray(x, dtype=np.float64)
    y = np.ascontiguousarray(y, dtype=np.float64)
    graph = ROOT.TGraph(len(x), x, y)
    graph.SetName(name)
    graph.SetTitle(title)
    graph.Write()
    return graph


def write_histogram(
    name: str,
    title: str,
    values: np.ndarray,
    n_bins: int = 60,
    value_range: tuple[float, float] | None = None,
) -> ROOT.TH1D:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    low, high = value_range if value_range is not None else robust_range(values)
    hist = ROOT.TH1D(name, title, n_bins, low, high)
    for value in values:
        hist.Fill(float(value))
    hist.Write()
    return hist


def write_labelled_histogram(
    name: str,
    title: str,
    names: list[str],
    values: np.ndarray,
) -> ROOT.TH1D:
    hist = ROOT.TH1D(name, title, len(names), 0.0, float(len(names)))
    for i, (label, value) in enumerate(zip(names, values), start=1):
        hist.SetBinContent(i, float(value))
        hist.GetXaxis().SetBinLabel(i, label)
    hist.Write()
    return hist


def make_gbdt_schematic(output_base: Path) -> ROOT.TCanvas:
    """Create a ROOT-native schematic of one gradient-boosting iteration."""
    canvas = ROOT.TCanvas("c_gbdt_schematic", "GBDT schematic", 1400, 460)
    canvas.SetMargin(0.0, 0.0, 0.0, 0.0)

    boxes = [
        (0.035, 0.48, 0.215, 0.78, "Current candidate scores", "F_{m-1}(#vec{x})"),
        (0.285, 0.48, 0.465, 0.78, "Compute ranking gradients", "LambdaRank"),
        (0.535, 0.48, 0.715, 0.78, "Fit a decision tree", "f_{m}(#vec{x})"),
        (0.785, 0.48, 0.965, 0.78, "Update the ensemble", "F_{m}=F_{m-1}+#eta f_{m}"),
    ]
    primitives = []
    for x1, y1, x2, y2, line1, line2 in boxes:
        box = ROOT.TPaveText(x1, y1, x2, y2, "NDC")
        box.SetFillColor(ROOT.kWhite)
        box.SetFillStyle(1001)
        box.SetLineColor(ROOT.kBlack)
        box.SetLineWidth(2)
        box.SetTextFont(132)
        box.SetTextSize(0.040)
        box.AddText(line1)
        box.AddText(line2)
        box.Draw()
        primitives.append(box)

    for x1, x2 in ((0.215, 0.285), (0.465, 0.535), (0.715, 0.785)):
        arrow = ROOT.TArrow(x1 + 0.005, 0.63, x2 - 0.005, 0.63, 0.018, "|>")
        arrow.SetLineWidth(2)
        arrow.SetFillColor(ROOT.kBlack)
        arrow.Draw()
        primitives.append(arrow)

    annotation = ROOT.TLatex()
    annotation.SetNDC(True)
    annotation.SetTextFont(132)
    annotation.SetTextAlign(22)
    annotation.SetTextSize(0.045)
    annotation.DrawLatex(0.50, 0.30, "Repeat for m = 1, #ldots, M")
    annotation.SetTextSize(0.038)
    annotation.DrawLatex(
        0.50,
        0.17,
        "Final ranking score:  F_{M}(#vec{x}) = F_{0}(#vec{x}) + #eta #sum_{m=1}^{M} f_{m}(#vec{x})",
    )
    primitives.append(annotation)

    canvas._python_primitives = primitives
    canvas.Modified()
    canvas.Update()
    canvas.SaveAs(str(output_base.with_name(output_base.name + "_gbdt_schematic.pdf")))
    return canvas


def create_efficiency(
    name: str,
    title: str,
    summary: pd.DataFrame,
    success_column: str,
    variable: str,
    n_bins: int,
    low: float,
    high: float,
) -> ROOT.TEfficiency:
    efficiency = ROOT.TEfficiency(name, title, n_bins, low, high)
    for _, row in summary.iterrows():
        efficiency.Fill(bool(row[success_column]), float(row[variable]))
    efficiency.Write()
    return efficiency


def sample_for_shap(test_df: pd.DataFrame) -> pd.DataFrame:
    rng = np.random.default_rng(RANDOM_SEED)
    events = test_df["event_id"].drop_duplicates().to_numpy()
    if len(events) > MAX_SHAP_EVENTS:
        events = rng.choice(events, size=MAX_SHAP_EVENTS, replace=False)
    sample = test_df[test_df["event_id"].isin(events)]
    if len(sample) > MAX_SHAP_ROWS:
        sample = sample.sample(MAX_SHAP_ROWS, random_state=RANDOM_SEED)
    return sample.reset_index(drop=True)


def calculate_shap(
    model: lgb.Booster,
    test_df: pd.DataFrame,
) -> tuple[pd.DataFrame, shap.Explanation, np.ndarray]:
    shap_df = sample_for_shap(test_df)
    x_shap = shap_df[FEATURES]
    explainer = shap.TreeExplainer(model)
    try:
        explanation = explainer(x_shap)
        shap_values = np.asarray(explanation.values)
    except TypeError:
        shap_values = np.asarray(explainer.shap_values(x_shap))
        explanation = shap.Explanation(
            values=shap_values,
            data=x_shap.to_numpy(),
            feature_names=FEATURES,
        )
    if shap_values.ndim != 2:
        raise RuntimeError(f"Unexpected SHAP array shape: {shap_values.shape}")
    return shap_df, explanation, shap_values


def save_python_shap_plots(
    explanation: shap.Explanation,
    shap_values: np.ndarray,
    shap_df: pd.DataFrame,
    mean_abs_shap: np.ndarray,
    output_base: Path,
) -> None:
    """Save plots that are substantially clearer in native SHAP/Matplotlib."""
    set_python_plot_style()

    plt.figure(figsize=(9.0, 7.5))
    shap.plots.beeswarm(explanation, max_display=N_SHAP_FEATURES, show=False)
    fig = plt.gcf()
    fig.axes[0].set_xlabel("SHAP value (impact on ranking score)")
    fig.savefig(output_base.with_name(output_base.name + "_shap_beeswarm.pdf"))
    plt.close(fig)

    top_features = np.argsort(mean_abs_shap)[::-1][:N_SHAP_DEPENDENCE]
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5))
    for ax, feature_index in zip(axes.flat, top_features):
        feature_name = FEATURES[feature_index]
        shap.dependence_plot(
            feature_name,
            shap_values,
            shap_df[FEATURES],
            interaction_index="auto",
            ax=ax,
            show=False,
        )
        ax.set_ylabel(f"SHAP value for {feature_name}")
    fig.tight_layout()
    fig.savefig(output_base.with_name(output_base.name + "_shap_dependence.pdf"))
    plt.close(fig)


def save_first_tree_plot(model: lgb.Booster, output_base: Path) -> None:
    """Render one constituent tree as a compact illustration of the GBDT."""
    set_python_plot_style()
    try:
        ax = lgb.plot_tree(
            model,
            tree_index=0,
            figsize=(22, 10),
            show_info=["split_gain", "internal_count", "leaf_count"],
            orientation="horizontal",
        )
        fig = ax.figure
        fig.savefig(output_base.with_name(output_base.name + "_first_tree.pdf"))
        plt.close(fig)
    except Exception as error:
        print(f"Skipping first-tree rendering: {error}")


def export_root_objects(
    output_file: Path,
    output_base: Path,
    model: lgb.Booster,
    evals_result: dict,
    test_df: pd.DataFrame,
    event_summary: pd.DataFrame,
    shap_df: pd.DataFrame,
    shap_values: np.ndarray,
) -> None:
    """Write the inputs needed for the final ROOT-based thesis figures."""
    root_file = ROOT.TFile(str(output_file), "RECREATE")
    if root_file.IsZombie():
        raise OSError(f"Could not create {output_file}")

    root_file.cd()
    schematic = make_gbdt_schematic(output_base)
    schematic.Write()

    root_file.mkdir("training").cd()
    for metric in ("ndcg@1", "ndcg@3"):
        for sample in ("train", "validation"):
            if metric not in evals_result[sample]:
                continue
            values = np.asarray(evals_result[sample][metric], dtype=float)
            iterations = np.arange(1, len(values) + 1, dtype=float)
            write_graph(
                f"g_{metric.replace('@', '_')}_{sample}",
                f"{sample.capitalize()} {metric};Boosting iteration;{metric.upper()}",
                iterations,
                values,
            )

    root_file.cd()
    root_file.mkdir("ranking").cd()
    ks, end_to_end, conditional = compute_topk_recovery(test_df)
    write_graph(
        "g_topk_end_to_end",
        "Signal-flash recovery;Maximum rank k;Recovery within top-k",
        ks,
        end_to_end,
    )
    write_graph(
        "g_topk_conditional",
        "Conditional signal-flash recovery;Maximum rank k;Recovery within top-k",
        ks,
        conditional,
    )

    truth_margin, top_two_margin, positive_rank = compute_score_diagnostics(test_df)
    write_histogram(
        "h_score_margin_truth",
        "Signal-background score margin;max(s_{signal}) - max(s_{background});Events",
        truth_margin,
    )
    write_histogram(
        "h_score_margin_top2",
        "Top-two score margin;s_{(1)} - s_{(2)};Events",
        top_two_margin,
    )
    positive_rank = np.minimum(positive_rank, MAX_TOP_K + 1)
    rank_hist = write_histogram(
        "h_best_signal_rank",
        "Rank of the highest-ranked signal flash;Signal-flash rank;Events",
        positive_rank,
        n_bins=MAX_TOP_K + 1,
        value_range=(0.5, MAX_TOP_K + 1.5),
    )
    rank_hist.GetXaxis().SetBinLabel(MAX_TOP_K + 1, f">{MAX_TOP_K}")
    rank_hist.Write("", ROOT.TObject.kOverwrite)
    write_histogram(
        "h_candidates_per_event",
        "Flash candidates per event;Number of candidates;Events",
        event_summary["n_candidates"].to_numpy(),
        n_bins=40,
        value_range=(0.5, 40.5),
    )
    for label, description in ((0, "background"), (1, "signal"), (2, "target")):
        write_histogram(
            f"h_score_label{label}",
            f"Ranking score: {description};LightGBM score;Candidates",
            test_df.loc[test_df["my_label"] == label, "score"].to_numpy(),
        )

    root_file.cd()
    root_file.mkdir("interpretation").cd()
    gain = model.feature_importance(importance_type="gain").astype(float)
    gain_order = np.argsort(gain)[::-1][:N_SHAP_FEATURES]
    write_labelled_histogram(
        "h_feature_importance_gain",
        "Feature importance (gain);Feature;Total gain",
        [FEATURES[i] for i in gain_order],
        gain[gain_order],
    )

    mean_abs_shap = np.mean(np.abs(shap_values), axis=0)
    shap_order = np.argsort(mean_abs_shap)[::-1][:N_SHAP_FEATURES]
    write_labelled_histogram(
        "h_feature_importance_shap",
        "Global SHAP importance;Feature;Mean |SHAP value|",
        [FEATURES[i] for i in shap_order],
        mean_abs_shap[shap_order],
    )
    for feature_index in shap_order[:N_SHAP_DEPENDENCE]:
        feature_name = FEATURES[feature_index]
        x_values = shap_df[feature_name].to_numpy(dtype=float)
        y_values = shap_values[:, feature_index]
        x_low, x_high = robust_range(x_values)
        y_low, y_high = robust_range(y_values)
        hist = ROOT.TH2D(
            f"h2_shap_{feature_name}",
            f"SHAP dependence: {feature_name};{feature_name};SHAP value",
            50, x_low, x_high,
            50, y_low, y_high,
        )
        for x_value, y_value in zip(x_values, y_values):
            if np.isfinite(x_value) and np.isfinite(y_value):
                hist.Fill(float(x_value), float(y_value))
        hist.Write()

    # Every algorithm is evaluated on the same untouched test events.
    root_file.cd()
    root_file.mkdir("performance").cd()
    max_drift = float(event_summary["drift"].max())
    max_drift = 1.01 * max_drift if max_drift > 0 else 1.0
    energy_low = 5.0
    energy_high = max(30.0, 1.01 * float(event_summary["e_true"].max()))
    methods = {
        "model": "GBDT",
        "maxpe": "Maximum PE",
        "nll": "Weighted NLL",
        "oracle": "Oracle",
    }

    # Use exactly the same symmetric binning for every method so that the
    # residual distributions can be overlaid without any rebinning.
    all_absx_residuals = np.concatenate([
        event_summary[f"{method}_absx_residual"].to_numpy(dtype=float)
        for method in methods
    ])
    residual_low, residual_high = robust_range(all_absx_residuals)
    residual_extent = max(abs(residual_low), abs(residual_high))
    residual_range = (-residual_extent, residual_extent)

    for method, label in methods.items():
        write_histogram(
            f"h_absx_reco_minus_absx_true_{method}",
            f"{label};|x_{{reco}}| - |x_{{true}}| [cm];Events",
            event_summary[f"{method}_absx_residual"].to_numpy(dtype=float),
            n_bins=80,
            value_range=residual_range,
        )
        write_histogram(
            f"h_zoom_absx_reco_minus_absx_true_{method}",
            f"{label};|x_{{reco}}| - |x_{{true}}| [cm];Events",
            event_summary[f"{method}_absx_residual"].to_numpy(dtype=float),
            n_bins=80,
            value_range=(-12,12),
        )
        write_histogram(
            f"h_zoom_absx_reco_minus_absx_true_{method}_correct",
            f"{label}, correct match;|x_{{reco}}| - |x_{{true}}| [cm];Events",
            event_summary.loc[event_summary[f"{method}_any"] > 0, f"{method}_absx_residual"].to_numpy(dtype=float),
            n_bins=80,
            value_range=(-12,12),
        )
        write_histogram(
            f"h_zoom_absx_reco_minus_absx_true_{method}_mismatch",
            f"{label}, mismatch;|x_{{reco}}| - |x_{{true}}| [cm];Events",
            event_summary.loc[event_summary[f"{method}_any"] == 0, f"{method}_absx_residual"].to_numpy(dtype=float),
            n_bins=80,
            value_range=(-12,12),
        )
        # Keep the old drift object names for existing ROOT plotting code.
        create_efficiency(
            f"he_eff_drift_{method}",
            f"{label};Drift distance [cm];Matching efficiency",
            event_summary,
            f"{method}_any",
            "drift", 30, 0.0, max_drift,
        )
        create_efficiency(
            f"he_eff_energy_{method}",
            f"{label};True neutrino energy [MeV];Matching efficiency",
            event_summary,
            f"{method}_any",
            "e_true", 25, energy_low, energy_high,
        )
        create_efficiency(
            f"he_eff_drift_{method}_target",
            f"{label}, target flash;Drift distance [cm];Target-flash efficiency",
            event_summary,
            f"{method}_target",
            "drift", 30, 0.0, max_drift,
        )

    # energy_bins = [(5, 7), (7, 9), (9, 11), (11, 13), (13, 15), (15, 17), (17, 30)]
    energy_bins = [(4, 12), (12, 20), (20, 30)]
    for e_low, e_high in energy_bins:
        energy_mid = int((e_low + e_high) / 2)
        subset = event_summary[
            (event_summary["e_true"] >= e_low) & (event_summary["e_true"] < e_high)
        ]
        for method, label in methods.items():
            create_efficiency(
                f"he_eff_drift_{method}_e_{energy_mid}",
                f"{label}, {e_low} <= E < {e_high} MeV;Drift distance [cm];Matching efficiency",
                subset,
                f"{method}_any",
                "drift", 30, 0.0, max_drift,
            )

    root_file.Close()


def print_and_save_performance(
    output_file: Path,
    summary: pd.DataFrame,
    train_df: pd.DataFrame,
    val_df: pd.DataFrame,
    test_df: pd.DataFrame,
    model: lgb.Booster,
) -> None:
    lines = [
        f"LightGBM version: {lgb.__version__}",
        f"Best iteration: {model.best_iteration}",
        f"Train events (rankable): {train_df['event_id'].nunique()}",
        f"Validation events (rankable): {val_df['event_id'].nunique()}",
        f"Test events (all signal clusters): {len(summary)}",
        f"Test events with candidates: {test_df['event_id'].nunique()}",
        f"Test oracle coverage (label > 0): {summary['oracle_any'].mean():.6f}",
        f"Test oracle coverage (label = 2): {summary['oracle_target'].mean():.6f}",
    ]
    for method in ("model", "maxpe", "nll"):
        end_to_end = summary[f"{method}_any"].mean()
        conditional = safe_ratio(
            int(summary[f"{method}_any"].sum()),
            int(summary["oracle_any"].sum()),
        )
        target = summary[f"{method}_target"].mean()
        lines.extend([
            f"{method} end-to-end efficiency (label > 0): {end_to_end:.6f}",
            f"{method} conditional efficiency (label > 0 exists): {conditional:.6f}",
            f"{method} target-flash efficiency (label = 2): {target:.6f}",
        ])

    text = "\n".join(lines) + "\n"
    print(text)
    with output_file.open("w", encoding="utf-8") as handle:
        handle.write(text)

# check whether it exists an event with label = 1 but without label = 2

def main() -> None:
    data = load_dataset()
    context = data["context"]
    geom_identifier = context["geom_identifier"]
    anode_x = context["anode_x"]
    print(f"Using geometry: {geom_identifier}, anode_x = {anode_x} cm")
    output_base = context["input_dir"] / f"MLL_LightGBM_{context['tag']}"

    df = data["df"]
    label_1_without_label_2 = df.groupby("event_id")["my_label"].apply(
        lambda x: (1 in x.values) and (2 not in x.values)
    )
    if label_1_without_label_2.any():
        # Physical case: the target (cheat) flash fails the preselection while
        # another flash with purity > 0 passes. Kept: correct for "any", a
        # failure for "target".
        print(f"WARNING: {int(label_1_without_label_2.sum())} events have a label-1 "
              "candidate but no label-2 candidate (target flash not preselected)")

    train_all, validation_all, test_df = data["train_all"], data["validation_all"], data["test_df"]
    train_df = keep_rankable_events(train_all)
    val_df = keep_rankable_events(validation_all)
    print(
        "Event split (all/rankable): "
        f"train {train_all['event_id'].nunique()}/{train_df['event_id'].nunique()}, "
        f"validation {validation_all['event_id'].nunique()}/{val_df['event_id'].nunique()}, "
        f"test {test_df['event_id'].nunique()}"
    )

    train_data = lgb.Dataset(
        train_df[FEATURES],
        label=train_df["my_label"],
        group=group_sizes(train_df),
        feature_name=FEATURES,
    )
    validation_data = lgb.Dataset(
        val_df[FEATURES],
        label=val_df["my_label"],
        group=group_sizes(val_df),
        feature_name=FEATURES,
        reference=train_data,
    )

    evals_result: dict = {}
    model = lgb.train(
        build_parameters(),
        train_data,
        valid_sets=[train_data, validation_data],
        valid_names=["train", "validation"],
        num_boost_round=NUM_BOOST_ROUND,
        callbacks=[
            lgb.early_stopping(EARLY_STOPPING_ROUNDS, first_metric_only=True),
            lgb.record_evaluation(evals_result),
        ],
    )

    test_df = test_df.copy()
    test_df["score"] = model.predict(test_df[FEATURES], num_iteration=model.best_iteration)
    event_summary = make_event_summary(test_df, geom_identifier, anode_x, data["test_events"])

    shap_df, explanation, shap_values = calculate_shap(model, test_df)
    mean_abs_shap = np.mean(np.abs(shap_values), axis=0)

    export_root_objects(
        output_base.with_name(output_base.name + "_thesis_objects.root"),
        output_base,
        model,
        evals_result,
        test_df,
        event_summary,
        shap_df,
        shap_values,
    )
    save_python_shap_plots(
        explanation,
        shap_values,
        shap_df,
        mean_abs_shap,
        output_base,
    )
    save_first_tree_plot(model, output_base)

    model.save_model(
        str(output_base.with_name(output_base.name + "_model.txt")),
        num_iteration=model.best_iteration,
    )
    event_summary.to_csv(output_base.with_name(output_base.name + "_test_events.csv"), index=False)
    print_and_save_performance(
        output_base.with_name(output_base.name + "_performance.txt"),
        event_summary,
        train_df,
        val_df,
        test_df,
        model,
    )


if __name__ == "__main__":
    main()
