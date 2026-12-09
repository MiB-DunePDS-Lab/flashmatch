"""Train the frozen flash-matching model and evaluate the untouched test set.

Run fm_optimization.py first.  This macro reads its best-configuration JSON,
trains one model on the complete development sample, and produces the final
test metrics and thesis objects.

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

import fm_LightGBM as fm


RANDOM_SEED = 571


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        default="./configs/ana_config.json",
        help="Analysis configuration file",
    )
    parser.add_argument(
        "--optimization",
        default=None,
        help="Best-configuration JSON; inferred from the sample when omitted",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=RANDOM_SEED,
        help="Must match the seed used by fm_optimization.py",
    )
    return parser.parse_args()


def load_context(config_file: Path):
    with config_file.open("r", encoding="utf-8") as handle:
        ana_config = json.load(handle)

    config_dir = config_file.parent
    with (config_dir / ana_config["sample_config_file"]).open(
        "r",
        encoding="utf-8",
    ) as handle:
        sample_config = json.load(handle)

    geom_identifier = sample_config["geom_identifier"]
    with (config_dir / f"{geom_identifier}.json").open(
        "r",
        encoding="utf-8",
    ) as handle:
        geometry_config = json.load(handle)

    input_dir = Path(sample_config["input_dir"])
    calib_method = ana_config["calib_method"]
    preselection_suffix = "_preselected" if ana_config["use_preselection"] else ""
    tag = f"{geom_identifier}_{calib_method}{preselection_suffix}"

    return {
        "input_dir": input_dir,
        "input_file": input_dir / f"MLL_Features_{tag}.root",
        "tag": tag,
        "geom_identifier": geom_identifier,
        "anode_x": float(geometry_config["anode_x"]),
    }


def load_and_split(context: dict, seed: int):
    dataframe = uproot.open(context["input_file"])["feature_tree"].arrays(library="pd")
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
    development_df = fm.keep_rankable_events(development_df)
    return development_df, test_df


def cv_curve(cv_history: dict, metric: str) -> list[float]:
    suffix = f"{metric}-mean"
    matches = [key for key in cv_history if key.endswith(suffix)]
    if len(matches) != 1:
        raise KeyError(f"Could not uniquely find {suffix!r} in {list(cv_history)}")
    return cv_history[matches[0]]


def performance_text(
    summary: pd.DataFrame,
    development_df: pd.DataFrame,
    test_df: pd.DataFrame,
    best_iteration: int,
    optimization: dict,
) -> str:
    lines = [
        f"LightGBM version: {lgb.__version__}",
        f"Final boosting iterations: {best_iteration}",
        f"Development events (rankable): {development_df['event_id'].nunique()}",
        f"Test events (all): {test_df['event_id'].nunique()}",
        f"CV top-1 efficiency: {optimization['best_metrics']['top1_any_mean']:.6f} "
        f"+/- {optimization['best_metrics']['top1_any_std']:.6f}",
        f"CV NDCG@1: {optimization['best_metrics']['ndcg1_mean']:.6f} "
        f"+/- {optimization['best_metrics']['ndcg1_std']:.6f}",
        f"Test oracle coverage (label > 0): {summary['oracle_any'].mean():.6f}",
        f"Test oracle coverage (label = 2): {summary['oracle_target'].mean():.6f}",
    ]

    for method in ("model", "maxpe", "nll"):
        end_to_end = float(summary[f"{method}_any"].mean())
        conditional = fm.safe_ratio(
            int(summary[f"{method}_any"].sum()),
            int(summary["oracle_any"].sum()),
        )
        target = float(summary[f"{method}_target"].mean())
        lines.extend([
            f"{method} end-to-end efficiency (label > 0): {end_to_end:.6f}",
            f"{method} conditional efficiency (label > 0 exists): {conditional:.6f}",
            f"{method} target-flash efficiency (label = 2): {target:.6f}",
        ])

    return "\n".join(lines) + "\n"


def main() -> None:
    args = parse_arguments()
    fm.RANDOM_SEED = args.seed
    context = load_context(Path(args.config))

    optimization_file = (
        Path(args.optimization)
        if args.optimization is not None
        else context["input_dir"] / f"MLL_LightGBM_optimization_{context['tag']}_best.json"
    )
    with optimization_file.open("r", encoding="utf-8") as handle:
        optimization = json.load(handle)

    if int(optimization["seed"]) != args.seed:
        raise ValueError(
            "The optimization and test seeds differ: "
            f"{optimization['seed']} != {args.seed}. "
            "This would change the reserved test events."
        )
    if optimization["metadata"]["tag"] != context["tag"]:
        raise ValueError(
            "The optimization file belongs to a different sample: "
            f"{optimization['metadata']['tag']} != {context['tag']}."
        )
    if optimization["features"] != fm.FEATURES:
        raise ValueError(
            "The FEATURES list differs from the one used during optimization."
        )

    development_df, test_df = load_and_split(context, args.seed)
    best_iteration = int(optimization["best_iteration"])
    parameters = optimization["best_parameters"].copy()

    # The number of trees is frozen by CV.  No early stopping or test-driven
    # choice is performed here.
    training_data = lgb.Dataset(
        development_df[fm.FEATURES],
        label=development_df["my_label"],
        group=fm.group_sizes(development_df),
        feature_name=fm.FEATURES,
    )
    training_history: dict = {}
    model = lgb.train(
        parameters,
        training_data,
        valid_sets=[training_data],
        valid_names=["train"],
        num_boost_round=best_iteration,
        callbacks=[
            lgb.record_evaluation(training_history),
            lgb.log_evaluation(period=50),
        ],
    )

    test_df = test_df.copy()
    test_df["score"] = model.predict(
        test_df[fm.FEATURES],
        num_iteration=best_iteration,
    )
    event_summary = fm.make_event_summary(
        test_df,
        context["geom_identifier"],
        context["anode_x"],
    )

    shap_df, explanation, shap_values = fm.calculate_shap(model, test_df)
    mean_abs_shap = np.mean(np.abs(shap_values), axis=0)

    # Add the mean CV validation curves to the final training history so that
    # export_root_objects() can produce the usual convergence objects.
    cv_history = optimization["cv_history"]
    evaluation_history = {
        "train": training_history.get("train", {}),
        "validation": {
            "ndcg@1": cv_curve(cv_history, "ndcg@1"),
            "ndcg@3": cv_curve(cv_history, "ndcg@3"),
        },
    }

    output_base = context["input_dir"] / f"MLL_LightGBM_final_{context['tag']}"
    fm.export_root_objects(
        output_base.with_name(output_base.name + "_thesis_objects.root"),
        output_base,
        model,
        evaluation_history,
        test_df,
        event_summary,
        shap_df,
        shap_values,
    )
    fm.save_python_shap_plots(
        explanation,
        shap_values,
        shap_df,
        mean_abs_shap,
        output_base,
    )
    fm.save_first_tree_plot(model, output_base)

    model.save_model(
        str(output_base.with_name(output_base.name + "_model.txt")),
        num_iteration=best_iteration,
    )
    with output_base.with_name(output_base.name + "_model.json").open(
        "w",
        encoding="utf-8",
    ) as handle:
        json.dump(model.dump_model(num_iteration=best_iteration), handle, indent=2)

    test_df.to_csv(
        output_base.with_name(output_base.name + "_test_candidates.csv"),
        index=False,
    )
    event_summary.to_csv(
        output_base.with_name(output_base.name + "_test_events.csv"),
        index=False,
    )

    report = performance_text(
        event_summary,
        development_df,
        test_df,
        best_iteration,
        optimization,
    )
    print("\n" + report)
    with output_base.with_name(output_base.name + "_performance.txt").open(
        "w",
        encoding="utf-8",
    ) as handle:
        handle.write(report)

    print(f"Loaded frozen configuration: {optimization_file}")
    print(f"Final ROOT objects: {output_base.with_name(output_base.name + '_thesis_objects.root')}")


if __name__ == "__main__":
    main()
