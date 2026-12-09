"""Grouped cross-validation tuning for the flash-matching LambdaRank model.

Run this macro before fm_test.py.  It never evaluates the reserved test set.
It writes:

* a CSV table containing every attempted hyperparameter configuration;
* a JSON file containing the selected configuration and its CV history.

The macro expects fm_LightGBM.py in the same directory (or on PYTHONPATH).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd
import uproot
from sklearn.model_selection import ParameterSampler

import fm_LightGBM as fm


RANDOM_SEED = 571
N_FOLDS = 5
N_RANDOM_TRIALS = 100
NUM_BOOST_ROUND = 2000
EARLY_STOPPING_ROUNDS = 50

# LABEL_GAIN is kept fixed because it defines the meaning of the relevance
# labels.  It should not be mixed with ordinary regularisation tuning.
LABEL_GAIN = [0, 2, 3]

SEARCH_SPACE = {
    "num_leaves": [7, 15, 31, 63, 127,],
    "min_data_in_leaf": [100, 200, 400, 800, 1200],
    "learning_rate": [0.03, 0.05, 0.08],
    "feature_fraction": [0.60, 0.70, 0.85, 1.00],
    "bagging_fraction": [0.70, 0.80, 0.90, 1.00],
    "lambda_l2": [0.0, 1.0, 5.0, 10.0],
    "lambdarank_truncation_level": [2, 4, 6, 8],
}

BASELINE = {
    "num_leaves": 15,
    "min_data_in_leaf": 400,
    "learning_rate": 0.05,
    "feature_fraction": 0.80,
    "bagging_fraction": 0.80,
    "lambda_l2": 1.0,
    "lambdarank_truncation_level": 4,
}


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        default="./configs/ana_config.json",
        help="Analysis configuration file",
    )
    parser.add_argument(
        "--trials",
        type=int,
        default=N_RANDOM_TRIALS,
        help="Number of random configurations, in addition to the baseline",
    )
    parser.add_argument(
        "--folds",
        type=int,
        default=N_FOLDS,
        help="Number of query-grouped cross-validation folds",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=RANDOM_SEED,
        help="Seed used for the event split, CV folds, and parameter sampling",
    )
    return parser.parse_args()


def load_analysis_data(config_file: Path, seed: int):
    with config_file.open("r", encoding="utf-8") as handle:
        ana_config = json.load(handle)

    config_dir = config_file.parent
    with (config_dir / ana_config["sample_config_file"]).open(
        "r",
        encoding="utf-8",
    ) as handle:
        sample_config = json.load(handle)

    input_dir = Path(sample_config["input_dir"])
    geom_identifier = sample_config["geom_identifier"]
    calib_method = ana_config["calib_method"]
    preselection_suffix = "_preselected" if ana_config["use_preselection"] else ""
    tag = f"{geom_identifier}_{calib_method}{preselection_suffix}"
    input_file = input_dir / f"MLL_Features_{tag}.root"

    dataframe = uproot.open(input_file)["feature_tree"].arrays(library="pd")
    dataframe = fm.add_relative_features(dataframe)
    dataframe = fm.validate_input(dataframe)

    train_all, validation_all, test_df = fm.split_by_event(dataframe, seed=seed)
    development_df = pd.concat(
        [train_all, validation_all],
        ignore_index=True,
    )
    development_df = (
        development_df
        .sort_values("event_id", kind="stable")
        .reset_index(drop=True)
    )

    n_development_all = development_df["event_id"].nunique()
    development_df = fm.keep_rankable_events(development_df)
    n_development_rankable = development_df["event_id"].nunique()

    print(f"Input: {input_file}")
    print(
        "Development events (all/rankable): "
        f"{n_development_all}/{n_development_rankable}"
    )
    print(f"Reserved test events (not evaluated): {test_df['event_id'].nunique()}")

    metadata = {
        "input_file": str(input_file),
        "input_dir": str(input_dir),
        "tag": tag,
        "n_development_all": int(n_development_all),
        "n_development_rankable": int(n_development_rankable),
        "n_test_reserved": int(test_df["event_id"].nunique()),
    }
    return development_df, metadata


def make_query_folds(
    group_sizes: list[int],
    n_splits: int,
    seed: int,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Create shuffled folds without separating candidates from one event."""
    group_sizes_array = np.asarray(group_sizes, dtype=int)
    if n_splits < 2 or n_splits > len(group_sizes_array):
        raise ValueError(
            f"n_splits must be in [2, {len(group_sizes_array)}], got {n_splits}"
        )

    rng = np.random.default_rng(seed)
    query_indices = rng.permutation(len(group_sizes_array))
    validation_queries = np.array_split(query_indices, n_splits)

    row_query = np.repeat(np.arange(len(group_sizes_array)), group_sizes_array)
    all_rows = np.arange(len(row_query))
    folds = []

    for fold_queries in validation_queries:
        validation_mask = np.isin(row_query, fold_queries)
        folds.append((all_rows[~validation_mask], all_rows[validation_mask]))

    return folds


def ranking_top1_metrics(predictions: np.ndarray, dataset: lgb.Dataset):
    """Evaluate top-1 success using complete query groups."""
    labels = dataset.get_label().astype(int)
    groups = np.asarray(dataset.get_group(), dtype=int)
    starts = np.concatenate(([0], np.cumsum(groups)[:-1]))
    query_ids = np.repeat(np.arange(len(groups)), groups)

    maximum_scores = np.maximum.reduceat(predictions, starts)
    row_indices = np.arange(len(predictions))
    is_maximum = predictions == maximum_scores[query_ids]
    selected_indices = np.minimum.reduceat(
        np.where(is_maximum, row_indices, len(predictions)),
        starts,
    )
    selected_labels = labels[selected_indices]

    top1_any = float(np.mean(selected_labels > 0))

    target_available = np.maximum.reduceat(
        (labels == 2).astype(np.int8),
        starts,
    ).astype(bool)
    top1_target = (
        float(np.mean(selected_labels[target_available] == 2))
        if np.any(target_available)
        else 0.0
    )

    return [
        ("top1_any", top1_any, True),
        ("top1_target", top1_target, True),
    ]


def metric_key(cv_history: dict, metric: str, statistic: str) -> str:
    suffix = f"{metric}-{statistic}"
    matches = [key for key in cv_history if key.endswith(suffix)]
    if len(matches) != 1:
        raise KeyError(f"Could not uniquely find {suffix!r} in {list(cv_history)}")
    return matches[0]


def to_python(value):
    return value.item() if isinstance(value, np.generic) else value


def make_trials(n_trials: int, seed: int) -> list[dict]:
    sampled = list(ParameterSampler(
        SEARCH_SPACE,
        n_iter=n_trials,
        random_state=seed,
    ))
    candidates = [BASELINE.copy(), *sampled]

    # Remove an accidental duplicate of the explicitly included baseline.
    unique_trials = []
    seen = set()
    for trial in candidates:
        clean_trial = {key: to_python(value) for key, value in trial.items()}
        identity = tuple(sorted(clean_trial.items()))
        if identity not in seen:
            seen.add(identity)
            unique_trials.append(clean_trial)
    return unique_trials


def parameters_for_trial(trial: dict, seed: int) -> dict:
    fm.RANDOM_SEED = seed
    parameters = fm.build_parameters()
    parameters.update(trial)
    parameters.update({
        "label_gain": LABEL_GAIN,
        "feature_pre_filter": False,
        "seed": seed,
        "feature_fraction_seed": seed,
        "bagging_seed": seed,
        "data_random_seed": seed,
    })

    if parameters["bagging_fraction"] < 1.0:
        if fm.lightgbm_version_tuple() >= (4, 6):
            parameters["bagging_freq"] = 1
            parameters["bagging_by_query"] = True
        else:
            parameters["bagging_fraction"] = 1.0
            parameters["bagging_freq"] = 0
            parameters.pop("bagging_by_query", None)
    else:
        parameters["bagging_freq"] = 0
        parameters.pop("bagging_by_query", None)

    return parameters


def main() -> None:
    args = parse_arguments()
    fm.RANDOM_SEED = args.seed

    development_df, metadata = load_analysis_data(Path(args.config), args.seed)
    development_groups = fm.group_sizes(development_df)
    folds = make_query_folds(development_groups, args.folds, args.seed)

    cv_dataset = lgb.Dataset(
        development_df[fm.FEATURES],
        label=development_df["my_label"],
        group=development_groups,
        feature_name=fm.FEATURES,
        free_raw_data=False,
        params={"feature_pre_filter": False},
    )

    trials = make_trials(args.trials, args.seed)
    rows = []
    histories = []

    for trial_index, trial in enumerate(trials):
        print(f"\nTrial {trial_index + 1}/{len(trials)}: {trial}")
        parameters = parameters_for_trial(trial, args.seed)

        history = lgb.cv(
            params=parameters,
            train_set=cv_dataset,
            folds=folds,
            num_boost_round=NUM_BOOST_ROUND,
            feval=ranking_top1_metrics,
            callbacks=[
                lgb.early_stopping(
                    EARLY_STOPPING_ROUNDS,
                    first_metric_only=True,
                    verbose=False,
                ),
                lgb.log_evaluation(period=0),
            ],
            return_cvbooster=False,
        )

        ndcg1_mean = metric_key(history, "ndcg@1", "mean")
        ndcg1_std = metric_key(history, "ndcg@1", "stdv")
        ndcg3_mean = metric_key(history, "ndcg@3", "mean")
        top1_mean = metric_key(history, "top1_any", "mean")
        top1_std = metric_key(history, "top1_any", "stdv")
        target_mean = metric_key(history, "top1_target", "mean")

        row = {
            "trial": trial_index,
            **trial,
            "effective_bagging_fraction": parameters["bagging_fraction"],
            "best_iteration": len(history[ndcg1_mean]),
            "top1_any_mean": history[top1_mean][-1],
            "top1_any_std": history[top1_std][-1],
            "top1_target_mean": history[target_mean][-1],
            "ndcg1_mean": history[ndcg1_mean][-1],
            "ndcg1_std": history[ndcg1_std][-1],
            "ndcg3_mean": history[ndcg3_mean][-1],
        }
        rows.append(row)
        histories.append(history)
        print(
            f"  top1_any = {row['top1_any_mean']:.6f} "
            f"+/- {row['top1_any_std']:.6f}; "
            f"NDCG@1 = {row['ndcg1_mean']:.6f}; "
            f"iteration = {row['best_iteration']}"
        )

    results = pd.DataFrame(rows).sort_values(
        ["top1_any_mean", "ndcg1_mean", "top1_any_std"],
        ascending=[False, False, True],
    ).reset_index(drop=True)

    input_dir = Path(metadata["input_dir"])
    tag = metadata["tag"]
    csv_file = input_dir / f"MLL_LightGBM_optimization_{tag}.csv"
    json_file = input_dir / f"MLL_LightGBM_optimization_{tag}_best.json"
    results.to_csv(csv_file, index=False)

    best_trial_index = int(results.iloc[0]["trial"])
    best_trial = trials[best_trial_index]
    best_history = histories[best_trial_index]
    best_parameters = parameters_for_trial(best_trial, args.seed)

    payload = {
        "format_version": 1,
        "lightgbm_version": lgb.__version__,
        "selection_rule": "maximize top1_any_mean, then ndcg1_mean, then minimize top1_any_std",
        "seed": args.seed,
        "n_folds": args.folds,
        "n_trials": len(trials),
        "label_gain": LABEL_GAIN,
        "features": fm.FEATURES,
        "metadata": metadata,
        "best_iteration": int(results.iloc[0]["best_iteration"]),
        "best_parameters": {
            key: to_python(value) for key, value in best_parameters.items()
        },
        "best_metrics": {
            "top1_any_mean": float(results.iloc[0]["top1_any_mean"]),
            "top1_any_std": float(results.iloc[0]["top1_any_std"]),
            "top1_target_mean": float(results.iloc[0]["top1_target_mean"]),
            "ndcg1_mean": float(results.iloc[0]["ndcg1_mean"]),
            "ndcg1_std": float(results.iloc[0]["ndcg1_std"]),
            "ndcg3_mean": float(results.iloc[0]["ndcg3_mean"]),
        },
        "cv_history": {
            key: [float(value) for value in values]
            for key, values in best_history.items()
        },
    }
    with json_file.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)

    print("\nBest configurations:")
    print(results.head(10).to_string(index=False))
    print(f"\nSaved trial table: {csv_file}")
    print(f"Saved frozen configuration: {json_file}")
    print("The reserved test set has not been evaluated.")


if __name__ == "__main__":
    main()
