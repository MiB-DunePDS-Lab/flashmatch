"""Efficiency and purity of flash matching with a stage-2 match-quality classifier.

Every flash-matching method always selects a flash, so on its own it has no
purity: one cannot tell a correct match from a wrong one.  This macro adds an
accept/reject decision on top of the LambdaRank ranker of fm_LightGBM.py:

1.  Out-of-fold ranker scores are produced for every development event
    (train + validation of fm_LightGBM.py), including events without any
    correct candidate, using the ranker configuration of fm_LightGBM.py.
2.  For each event the ranker's top-1 candidate is described by its own
    features plus the ranking context (score margin, softmax probability,
    agreement with lambda' and max-PE, differences to the runner-up).
3.  A binary LightGBM classifier per truth definition predicts whether the
    top-1 match is correct; its out-of-fold outputs are calibrated with an
    isotonic regression, giving P(correct).
4.  Working points (thresholds on P(correct) or on simpler scores) are chosen
    on the development out-of-fold predictions for target purities and then
    evaluated once on the reserved test events.

Definitions (population: largest-charge signal cluster of every event, from
event_tree, including events without candidate flashes):

    efficiency = N(accepted and correct) / N(all events)
    purity     = N(accepted and correct) / N(accepted)

with "correct" = selected flash has label > 0 ("any": signal flash) or
label == 2 ("target": the target flash).

Run fm_LightGBM.py first: this macro reads its ranker model.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import lightgbm as lgb
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import ROOT
from sklearn.isotonic import IsotonicRegression
from sklearn.metrics import roc_auc_score

import fm_LightGBM as fm


N_FOLDS = 5
N_BOOTSTRAP = 500
PURITY_TARGETS = [0.90, 0.95, 0.98, 0.99]
DEFAULT_PURITY = 0.95
N_CURVE_POINTS = 300

DEFINITIONS = {
    "any": "signal flash (label > 0)",
    "target": "target flash (label = 2)",
}

CONTEXT_FEATURES = [
    "score_top1",
    "score_margin",
    "p1",
    "softmax_entropy",
    "n_candidates",
    "top1_is_lambda_best",
    "top1_is_maxpe",
    "d_nll_weighted_2",
    "d_total_pe_2",
    "d_time_diff_2",
]
CLASSIFIER_FEATURES = fm.FEATURES + CONTEXT_FEATURES

CLASSIFIER_NUM_BOOST_ROUND = 2000
CLASSIFIER_EARLY_STOPPING = 50

# Methods whose acceptance is a threshold on a score (higher = more confident).
# The selection is the ranker's top-1 except for lambda', which selects the
# minimum nll_weighted.
SCORED_METHODS = {
    "classifier": "Stage-2 classifier P(correct)",
    "ranker_p1": "Ranker softmax p_{1}",
    "ranker_margin": "Ranker score margin s_{1}-s_{2}",
    "lambda_gap": "#lambda' best-second gap",
}
# Methods without a confidence score: accept every event with candidates.
ACCEPT_ALL_METHODS = {
    "ranker": "Ranker top-1",
    "lambda": "#lambda' minimum",
    "maxpe": "Max PE",
}


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="./configs/ana_config.json",
                        help="Analysis configuration file")
    parser.add_argument("--seed", type=int, default=fm.RANDOM_SEED,
                        help="Must match the seed used by fm_LightGBM.py")
    parser.add_argument("--folds", type=int, default=N_FOLDS,
                        help="Event folds for the out-of-fold predictions")
    parser.add_argument("--bootstrap", type=int, default=N_BOOTSTRAP,
                        help="Bootstrap resamples for the test uncertainties")
    return parser.parse_args()


# -----------------------------------------------------------------------------
# Stage 1: ranker scores
# -----------------------------------------------------------------------------

def event_folds(event_ids: np.ndarray, n_folds: int, seed: int) -> list[np.ndarray]:
    shuffled = np.random.default_rng(seed).permutation(np.unique(event_ids))
    return np.array_split(shuffled, n_folds)


def oof_ranker_scores(
    development_df: pd.DataFrame,
    folds: list[np.ndarray],
    parameters: dict,
    n_rounds: int,
) -> np.ndarray:
    """Score every development candidate with a ranker that did not see its event."""
    scores = np.full(len(development_df), np.nan)
    for k, fold_events in enumerate(folds):
        held_out = development_df["event_id"].isin(fold_events).to_numpy()
        train = fm.keep_rankable_events(development_df.loc[~held_out])
        dataset = lgb.Dataset(
            train[fm.FEATURES],
            label=train["my_label"],
            group=fm.group_sizes(train),
            feature_name=fm.FEATURES,
        )
        model = lgb.train(parameters, dataset, num_boost_round=n_rounds)
        scores[held_out] = model.predict(development_df.loc[held_out, fm.FEATURES])
        print(f"  ranker fold {k + 1}/{len(folds)}: trained on "
              f"{train['event_id'].nunique()} events, scored {held_out.sum()} candidates")
    return scores


# -----------------------------------------------------------------------------
# Event table: one row per event with candidates
# -----------------------------------------------------------------------------

def build_event_table(df: pd.DataFrame) -> pd.DataFrame:
    """Describe each event by its ranker top-1 candidate and the ranking context.

    ``df`` must contain a ``score`` column.  Also stores the selections of the
    lambda' and max-PE baselines and the truth labels of all selections.
    """
    df = df.sort_values(["event_id", "score"], ascending=[True, False], kind="stable")
    df = df.reset_index(drop=True)
    g = df.groupby("event_id", sort=False)

    shifted = df["score"] - g["score"].transform("max")
    weights = np.exp(shifted)
    probabilities = weights / weights.groupby(df["event_id"]).transform("sum")
    entropy = (-(probabilities * np.log(np.clip(probabilities, 1e-300, None))))
    entropy = entropy.groupby(df["event_id"]).sum()

    rank = g.cumcount()
    top1 = df[rank == 0].set_index("event_id")
    top2 = df[rank == 1].set_index("event_id")

    table = top1[fm.FEATURES + ["my_label", "x_reco", "x_true", "e_true"]].copy()
    table["score_top1"] = top1["score"]
    table["score_margin"] = top1["score"] - top2["score"].reindex(top1.index)
    table["p1"] = probabilities[rank == 0].to_numpy()
    table["softmax_entropy"] = entropy.reindex(top1.index)
    table["n_candidates"] = g.size().reindex(top1.index)
    table["d_nll_weighted_2"] = top2["nll_weighted"].reindex(top1.index) - top1["nll_weighted"]
    table["d_total_pe_2"] = top2["total_pe"].reindex(top1.index) - top1["total_pe"]
    table["d_time_diff_2"] = top2["time_diff"].reindex(top1.index) - top1["time_diff"]

    top1_row = pd.Series(df.index[rank == 0], index=top1.index)
    lambda_row = g["nll_weighted"].idxmin()
    maxpe_row = g["total_pe"].idxmax()
    lambda_best = df.loc[lambda_row].set_index("event_id")
    maxpe_best = df.loc[maxpe_row].set_index("event_id")
    table["top1_is_lambda_best"] = (top1_row == lambda_row.reindex(top1.index)).astype(int)
    table["top1_is_maxpe"] = (top1_row == maxpe_row.reindex(top1.index)).astype(int)

    # Truth of each method's selection
    table["ranker_label"] = top1["my_label"]
    table["lambda_label"] = lambda_best["my_label"].reindex(top1.index)
    table["maxpe_label"] = maxpe_best["my_label"].reindex(top1.index)
    for definition in DEFINITIONS:
        table[f"y_{definition}"] = correct(table["ranker_label"], definition)

    # Confidence scores of the simple acceptance methods.  With a single
    # candidate there is no runner-up, so these scores carry no information
    # (p1 = 1 trivially): such events are accepted only by the loosest cut.
    # They are far from certain matches (~20% purity on HD central nu_e CC).
    single = table["n_candidates"] == 1
    no_information = -1e30
    table["ranker_p1_score"] = table["p1"].where(~single, no_information)
    table["ranker_margin_score"] = table["score_margin"].where(~single, no_information)
    table["lambda_gap_score"] = top1["nll_best_second_gap"].where(~single, no_information)
    return table.reset_index()


def correct(labels: pd.Series | np.ndarray, definition: str) -> np.ndarray:
    labels = np.asarray(labels)
    return (labels > 0) if definition == "any" else (labels == 2)


# -----------------------------------------------------------------------------
# Stage 2: match-quality classifier
# -----------------------------------------------------------------------------

def classifier_parameters(seed: int) -> dict:
    return {
        "objective": "binary",
        "metric": "binary_logloss",
        "learning_rate": 0.05,
        "num_leaves": 31,
        "min_data_in_leaf": 200,
        "feature_fraction": 0.8,
        "bagging_fraction": 0.8,
        "bagging_freq": 1,
        "lambda_l2": 1.0,
        "seed": seed,
        "feature_fraction_seed": seed,
        "bagging_seed": seed,
        "data_random_seed": seed,
        "verbose": -1,
    }


def train_classifier(
    development: pd.DataFrame,
    target: str,
    folds: list[np.ndarray],
    seed: int,
) -> tuple[lgb.Booster, IsotonicRegression, np.ndarray, int]:
    """Return the final model, its calibration, calibrated OOF predictions and rounds."""
    parameters = classifier_parameters(seed)
    X = development[CLASSIFIER_FEATURES]
    y = development[target].astype(int).to_numpy()
    fold_index = [
        (np.flatnonzero(~development["event_id"].isin(f).to_numpy()),
         np.flatnonzero(development["event_id"].isin(f).to_numpy()))
        for f in folds
    ]

    # Number of rounds from grouped CV, then clean out-of-fold predictions
    history = lgb.cv(
        parameters,
        lgb.Dataset(X, label=y, feature_name=CLASSIFIER_FEATURES),
        num_boost_round=CLASSIFIER_NUM_BOOST_ROUND,
        folds=fold_index,
        callbacks=[lgb.early_stopping(CLASSIFIER_EARLY_STOPPING, verbose=False)],
    )
    n_rounds = len(next(iter(history.values())))

    raw_oof = np.full(len(development), np.nan)
    for train_index, held_out_index in fold_index:
        model = lgb.train(
            parameters,
            lgb.Dataset(X.iloc[train_index], label=y[train_index], feature_name=CLASSIFIER_FEATURES),
            num_boost_round=n_rounds,
        )
        raw_oof[held_out_index] = model.predict(X.iloc[held_out_index])

    calibration = IsotonicRegression(y_min=0.0, y_max=1.0, out_of_bounds="clip")
    calibrated_oof = calibration.fit_transform(raw_oof, y)

    final_model = lgb.train(
        parameters,
        lgb.Dataset(X, label=y, feature_name=CLASSIFIER_FEATURES),
        num_boost_round=n_rounds,
    )
    print(f"  classifier '{target}': {n_rounds} rounds, "
          f"OOF AUC = {roc_auc_score(y, raw_oof):.4f}")
    return final_model, calibration, calibrated_oof, n_rounds


# -----------------------------------------------------------------------------
# Efficiency / purity
# -----------------------------------------------------------------------------

def eff_pur_curve(score: np.ndarray, is_correct: np.ndarray, n_all: int):
    """Efficiency and purity for every threshold (accept score >= threshold).

    Events without candidates (score = -inf) can never be accepted; they only
    enter through ``n_all``.
    """
    selectable = score > -np.inf
    score, is_correct = score[selectable], is_correct[selectable]
    order = np.argsort(-score, kind="stable")
    sorted_score = score[order]
    cumulative_correct = np.cumsum(is_correct[order])
    n_accepted = np.arange(1, len(score) + 1)
    # Ties: a threshold accepts every event with the same score
    last_of_tie = np.r_[sorted_score[1:] != sorted_score[:-1], True]
    thresholds = sorted_score[last_of_tie]
    efficiency = cumulative_correct[last_of_tie] / n_all
    purity = cumulative_correct[last_of_tie] / n_accepted[last_of_tie]
    return thresholds, efficiency, purity


def threshold_for_purity(score: np.ndarray, is_correct: np.ndarray, n_all: int, target: float) -> float:
    """Loosest threshold whose purity reaches the target (maximum efficiency)."""
    thresholds, _, purity = eff_pur_curve(score, is_correct, n_all)
    valid = np.flatnonzero(purity >= target)
    return float(thresholds[valid[-1]]) if len(valid) else np.inf


def accept(score: np.ndarray, threshold: float | None) -> np.ndarray:
    """Accepted events: ``threshold=None`` accepts every event with candidates,
    an infinite threshold (purity target unreachable) accepts none."""
    if threshold is None:
        return score > -np.inf
    if threshold == np.inf:
        return np.zeros(len(score), dtype=bool)
    return score >= threshold


def eff_pur_at(accepted: np.ndarray, is_correct: np.ndarray, n_all: int) -> tuple[float, float, int]:
    n_accepted = int(accepted.sum())
    n_good = int((accepted & is_correct).sum())
    return n_good / n_all, fm.safe_ratio(n_good, n_accepted), n_accepted


def bootstrap_eff_pur(accepted: np.ndarray, is_correct: np.ndarray, n_resamples: int, seed: int):
    """68% intervals of efficiency and purity from resampling all test events."""
    rng = np.random.default_rng(seed)
    good = (accepted & is_correct).astype(np.int64)
    acc = accepted.astype(np.int64)
    n = len(accepted)
    efficiencies, purities = [], []
    for _ in range(n_resamples):
        index = rng.integers(0, n, n)
        n_good = good[index].sum()
        efficiencies.append(n_good / n)
        n_acc = acc[index].sum()
        purities.append(n_good / n_acc if n_acc else np.nan)
    eff_lo, eff_hi = np.nanpercentile(efficiencies, [16, 84])
    pur_lo, pur_hi = np.nanpercentile(purities, [16, 84])
    return eff_lo, eff_hi, pur_lo, pur_hi


def pad_to_all_events(table: pd.DataFrame, events: pd.DataFrame) -> pd.DataFrame:
    """Add events without candidates (never accepted, never correct)."""
    missing = events[~events["event_id"].isin(table["event_id"])]
    padding = pd.DataFrame({
        "event_id": missing["event_id"].to_numpy(),
        "x_true": missing["x_true"].to_numpy(),
        "e_true": missing["e_true"].to_numpy(),
        "n_candidates": 0,
    })
    return pd.concat([table, padding], ignore_index=True)


def method_columns(table: pd.DataFrame, method: str, definition: str):
    """Score and correctness of a method's selection (NaN score = no candidates)."""
    if method == "classifier":
        score = table[f"p_{definition}"]
        label = table["ranker_label"]
    elif method == "ranker_p1":
        score, label = table["ranker_p1_score"], table["ranker_label"]
    elif method == "ranker_margin":
        score, label = table["ranker_margin_score"], table["ranker_label"]
    elif method == "lambda_gap":
        score, label = table["lambda_gap_score"], table["lambda_label"]
    else:  # accept-all methods
        label = table[f"{method}_label"]
        score = pd.Series(np.where(table["n_candidates"] > 0, 1.0, np.nan), index=table.index)
    has_candidates = table["n_candidates"].to_numpy() > 0
    score = np.where(has_candidates, score.to_numpy(dtype=float), -np.inf)
    is_correct = has_candidates & correct(label.fillna(0).to_numpy(), definition)
    return score, is_correct


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------

def main() -> None:
    args = parse_arguments()
    fm.RANDOM_SEED = args.seed
    data = fm.load_dataset(Path(args.config), args.seed)
    context = data["context"]
    output_base = context["input_dir"] / f"MLL_MatchQuality_{context['tag']}"

    ranker_file = context["input_dir"] / f"MLL_LightGBM_{context['tag']}_model.txt"
    if not ranker_file.exists():
        raise FileNotFoundError(f"{ranker_file} not found: run fm_LightGBM.py first")
    ranker = lgb.Booster(model_file=str(ranker_file))
    n_rounds = ranker.current_iteration()
    ranker_parameters = fm.build_parameters()
    print(f"Ranker: {ranker_file.name}, {n_rounds} iterations")

    development_df = pd.concat([data["train_all"], data["validation_all"]], ignore_index=True)
    development_df = development_df.sort_values("event_id", kind="stable").reset_index(drop=True)
    development_events = pd.concat([data["train_events"], data["validation_events"]], ignore_index=True)
    test_df = data["test_df"].copy()
    test_events = data["test_events"]

    folds = event_folds(development_events["event_id"].to_numpy(), args.folds, args.seed)

    print("Out-of-fold ranker scores on the development sample")
    development_df["score"] = oof_ranker_scores(development_df, folds, ranker_parameters, n_rounds)
    test_df["score"] = ranker.predict(test_df[fm.FEATURES], num_iteration=n_rounds)

    development = build_event_table(development_df)
    test = build_event_table(test_df)

    print("Stage-2 classifiers")
    models = {}
    for definition in DEFINITIONS:
        model, calibration, calibrated_oof, _ = train_classifier(
            development, f"y_{definition}", folds, args.seed,
        )
        development[f"p_{definition}"] = calibrated_oof
        test[f"p_{definition}"] = calibration.predict(model.predict(test[CLASSIFIER_FEATURES]))
        models[definition] = model
        model.save_model(str(output_base.with_name(output_base.name + f"_classifier_{definition}.txt")))

    development_all = pad_to_all_events(development, development_events)
    test_all = pad_to_all_events(test, test_events)
    n_dev, n_test = len(development_all), len(test_all)
    geom, anode_x = context["geom_identifier"], context["anode_x"]
    test_all["drift"] = (
        test_all["x_true"].abs() if geom == "dune10kt" else (anode_x - test_all["x_true"]).abs()
    )

    # --- Working points: thresholds from development, evaluated on test ------
    rows = []
    for definition in DEFINITIONS:
        for method in [*SCORED_METHODS, *ACCEPT_ALL_METHODS]:
            dev_score, dev_correct = method_columns(development_all, method, definition)
            test_score, test_correct = method_columns(test_all, method, definition)
            has_candidates = test_all["n_candidates"].to_numpy() > 0
            auc = (
                roc_auc_score(test_correct[has_candidates],
                              test_score[has_candidates])
                if method in SCORED_METHODS else np.nan
            )
            targets = PURITY_TARGETS if method in SCORED_METHODS else [np.nan]
            for purity_target in targets:
                threshold = (
                    threshold_for_purity(dev_score, dev_correct, n_dev, purity_target)
                    if method in SCORED_METHODS else None
                )
                dev_accepted = accept(dev_score, threshold)
                test_accepted = accept(test_score, threshold)
                dev_eff, dev_pur, _ = eff_pur_at(dev_accepted, dev_correct, n_dev)
                eff, pur, n_acc = eff_pur_at(test_accepted, test_correct, n_test)
                eff_lo, eff_hi, pur_lo, pur_hi = bootstrap_eff_pur(
                    test_accepted, test_correct, args.bootstrap, args.seed,
                )
                rows.append({
                    "definition": definition,
                    "method": method,
                    "purity_target": purity_target,
                    "threshold": np.nan if threshold is None else threshold,
                    "dev_efficiency": dev_eff,
                    "dev_purity": dev_pur,
                    "test_efficiency": eff,
                    "test_efficiency_lo": eff_lo,
                    "test_efficiency_hi": eff_hi,
                    "test_purity": pur,
                    "test_purity_lo": pur_lo,
                    "test_purity_hi": pur_hi,
                    "test_accepted": n_acc,
                    "test_auc": auc,
                })
                if method == "classifier" and purity_target == DEFAULT_PURITY:
                    test_all[f"accepted_{definition}"] = test_accepted.astype(int)
                    test_all[f"correct_{definition}"] = test_correct.astype(int)
                    test_all[f"good_{definition}"] = (test_accepted & test_correct).astype(int)
    working_points = pd.DataFrame(rows)

    # --- ROOT objects ----------------------------------------------------------
    root_path = output_base.with_name(output_base.name + ".root")
    root_file = ROOT.TFile(str(root_path), "RECREATE")
    root_file.mkdir("curves").cd()
    curves = {}
    for definition in DEFINITIONS:
        for method, label in SCORED_METHODS.items():
            score, is_correct = method_columns(test_all, method, definition)
            _, efficiency, purity = eff_pur_curve(score, is_correct, n_test)
            step = max(1, len(efficiency) // N_CURVE_POINTS)
            efficiency, purity = np.r_[efficiency[::step], efficiency[-1]], np.r_[purity[::step], purity[-1]]
            curves[(definition, method)] = (efficiency, purity)
            fm.write_graph(f"g_eff_vs_pur_{method}_{definition}",
                           f"{label}, {DEFINITIONS[definition]};Purity;Efficiency",
                           purity, efficiency)
        for method, label in ACCEPT_ALL_METHODS.items():
            point = working_points[(working_points["definition"] == definition)
                                   & (working_points["method"] == method)].iloc[0]
            fm.write_graph(f"g_eff_vs_pur_{method}_{definition}_acceptall",
                           f"{label} (accept all), {DEFINITIONS[definition]};Purity;Efficiency",
                           np.array([point["test_purity"]]), np.array([point["test_efficiency"]]))

    max_drift = float(np.nanmax(test_all["drift"])) if len(test_all) else 1.0
    stratifications = [
        ("energy", "e_true", "True neutrino energy [MeV]", 13, 4.0, 30.0),
        ("drift", "drift", "Drift distance [cm]", 30, 0.0, max_drift),
        ("ncand", "n_candidates", "Number of candidate flashes", 30, -0.5, 29.5),
    ]
    for directory, subset_name in (("efficiency", None), ("purity", "accepted")):
        root_file.cd()
        root_file.mkdir(directory).cd()
        for definition in DEFINITIONS:
            title_kind = "Efficiency" if directory == "efficiency" else "Purity"
            subset = test_all if subset_name is None else test_all[test_all[f"accepted_{definition}"] == 1]
            for name, column, axis_title, n_bins, low, high in stratifications:
                fm.create_efficiency(
                    f"he_{directory}_{name}_classifier_{definition}",
                    f"Classifier, purity target {DEFAULT_PURITY:.2f}, {DEFINITIONS[definition]};"
                    f"{axis_title};{title_kind}",
                    subset, f"good_{definition}" if directory == "efficiency" else f"correct_{definition}",
                    column, n_bins, low, high,
                )
                if directory == "efficiency":
                    fm.create_efficiency(
                        f"he_efficiency_{name}_ranker_acceptall_{definition}",
                        f"Ranker top-1 (accept all), {DEFINITIONS[definition]};{axis_title};Efficiency",
                        test_all, f"correct_{definition}", column, n_bins, low, high,
                    )

    root_file.cd()
    root_file.mkdir("calibration").cd()
    for definition in DEFINITIONS:
        has_candidates = test_all["n_candidates"] > 0
        probability = test_all.loc[has_candidates, f"p_{definition}"].to_numpy()
        outcome = test_all.loc[has_candidates, f"correct_{definition}"].to_numpy()
        bins = np.linspace(0.0, 1.0, 11)
        index = np.clip(np.digitize(probability, bins) - 1, 0, 9)
        filled = [b for b in range(10) if np.any(index == b)]
        fm.write_graph(f"g_reliability_{definition}",
                       f"Calibration, {DEFINITIONS[definition]};Mean predicted P(correct);Observed fraction correct",
                       np.array([probability[index == b].mean() for b in filled]),
                       np.array([outcome[index == b].mean() for b in filled]))
        fm.write_histogram(f"h_p_correct_{definition}",
                           f"{DEFINITIONS[definition]};P(correct);Events",
                           probability, n_bins=50, value_range=(0.0, 1.0))
    root_file.Close()

    # --- Figures ---------------------------------------------------------------
    fm.set_python_plot_style()
    figure, axes = plt.subplots(1, len(DEFINITIONS), figsize=(12, 5), sharey=True)
    for axis, definition in zip(np.atleast_1d(axes), DEFINITIONS):
        for method, label in SCORED_METHODS.items():
            efficiency, purity = curves[(definition, method)]
            axis.plot(purity, efficiency, label=label.replace("#lambda'", r"$\lambda'$")
                      .replace("p_{1}", r"$p_1$").replace("s_{1}-s_{2}", r"$s_1-s_2$"))
        for method, label in ACCEPT_ALL_METHODS.items():
            point = working_points[(working_points["definition"] == definition)
                                   & (working_points["method"] == method)].iloc[0]
            axis.plot(point["test_purity"], point["test_efficiency"], "o",
                      label=label.replace("#lambda'", r"$\lambda'$") + " (accept all)")
        selected = working_points[(working_points["definition"] == definition)
                                  & (working_points["method"] == "classifier")]
        axis.plot(selected["test_purity"], selected["test_efficiency"], "k*", markersize=10,
                  label="Classifier working points")
        axis.set_xlabel("Purity")
        axis.set_title(DEFINITIONS[definition])
        axis.set_xlim(0.5, 1.0)
        axis.grid(alpha=0.3)
    np.atleast_1d(axes)[0].set_ylabel("Efficiency")
    np.atleast_1d(axes)[0].legend(fontsize=9, loc="lower left")
    for suffix in ("pdf", "png"):
        figure.savefig(output_base.with_name(output_base.name + f"_eff_vs_purity.{suffix}"), dpi=200)
    plt.close(figure)

    # --- Tables ----------------------------------------------------------------
    working_points.to_csv(output_base.with_name(output_base.name + "_working_points.csv"), index=False)
    keep = ["event_id", "n_candidates", "x_true", "e_true", "drift", "ranker_label",
            "lambda_label", "maxpe_label", "score_top1", "score_margin", "p1"]
    keep += [c for d in DEFINITIONS for c in (f"p_{d}", f"accepted_{d}", f"correct_{d}")]
    test_all[keep].to_csv(output_base.with_name(output_base.name + "_test_events.csv"), index=False)

    lines = [
        f"Sample: {context['tag']}",
        f"Ranker: {ranker_file.name} ({n_rounds} iterations)",
        f"Development events: {n_dev} (with candidates: {len(development)})",
        f"Test events: {n_test} (with candidates: {len(test)})",
        "Thresholds chosen on development out-of-fold predictions; test values with 68% bootstrap intervals.",
        "",
    ]
    for definition, description in DEFINITIONS.items():
        lines.append(f"== Correct = {description}")
        lines.append(f"{'method':<15}{'pur. target':>12}{'threshold':>11}"
                     f"{'efficiency':>24}{'purity':>24}{'AUC':>8}")
        subset = working_points[working_points["definition"] == definition]
        for _, row in subset.iterrows():
            target = "accept all" if np.isnan(row["purity_target"]) else f"{row['purity_target']:.2f}"
            lines.append(
                f"{row['method']:<15}{target:>12}{row['threshold']:>11.4g}"
                f"{row['test_efficiency']:>10.4f} [{row['test_efficiency_lo']:.4f},{row['test_efficiency_hi']:.4f}]"
                f"{row['test_purity']:>10.4f} [{row['test_purity_lo']:.4f},{row['test_purity_hi']:.4f}]"
                f"{row['test_auc']:>8.4f}"
            )
        lines.append("")
    text = "\n".join(lines)
    print("\n" + text)
    with output_base.with_name(output_base.name + "_working_points.txt").open("w", encoding="utf-8") as handle:
        handle.write(text)
    print(f"ROOT objects: {root_path}")


if __name__ == "__main__":
    main()
