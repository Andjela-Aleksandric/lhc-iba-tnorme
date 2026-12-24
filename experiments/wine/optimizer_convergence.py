"""Sensitivity check for the finite parameter grids used in the Wine fits.

The check repeats the same training split on nested grids. It verifies that the
best training loss cannot increase when the grid is refined and records how much
the selected parameters move. This is a numerical resolution check, not a proof
of convergence to a continuous-parameter minimizer.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from experiments.wine.podele import parovi
from experiments.wine.trojke import trojke

GRID_SIZES = (257, 513, 1025)
OUT = Path(__file__).resolve().parent


def run(seed: int = 2026, grid_sizes=GRID_SIZES, write: bool = True):
    grid_sizes = tuple(int(x) for x in grid_sizes)
    if len(grid_sizes) < 2 or any(x < 3 for x in grid_sizes):
        raise ValueError("At least two grid sizes >= 3 are required.")
    if any(b != 2*a-1 for a, b in zip(grid_sizes, grid_sizes[1:])):
        raise ValueError("Grid sizes must be nested: each next size is 2*n-1.")

    pair_runs, triad_runs = {}, {}
    for size in grid_sizes:
        _, pair_detail = parovi(seed, return_details=True, grid_size=size)
        _, triad_detail = trojke(seed, return_details=True, grid_size=size)
        pair_runs[size] = pair_detail
        triad_runs[size] = triad_detail

    rows = []
    for size in grid_sizes:
        pair = pair_runs[size]
        pair = pair[pair["model"].isin(["Frank_ucenje", "SS_ucenje"])]
        for model, frame in pair.groupby("model"):
            rows.append({
                "seed": seed, "grid_size": size, "scope": "pairs", "model": model,
                "mean_training_mse": float(frame["mse_train"].mean()),
                "max_training_mse": float(frame["mse_train"].max()),
                "n_cases": int(len(frame)),
            })

        triad = triad_runs[size]
        for model in ("LHC_trojke", "Frank_trojke", "SS_trojke"):
            column = "mse_train_" + model
            rows.append({
                "seed": seed, "grid_size": size, "scope": "triads", "model": model,
                "mean_training_mse": float(triad[column].mean()),
                "max_training_mse": float(triad[column].max()),
                "n_cases": int(len(triad)),
            })

    summary = pd.DataFrame(rows)
    for (scope, model), frame in summary.groupby(["scope", "model"]):
        ordered = frame.sort_values("grid_size")
        losses = ordered["mean_training_mse"].to_numpy()
        if np.any(np.diff(losses) > 1e-12):
            raise AssertionError(
                f"Best training loss increased after grid refinement for {scope}/{model}."
            )

    # Compare each case on consecutive nested grids, not just aggregate averages.
    parameter_changes = []
    for model in ("Frank_ucenje", "SS_ucenje"):
        merged = None
        for size in grid_sizes:
            frame = pair_runs[size]
            frame = frame[frame["model"] == model][
                ["feature_1", "feature_2", "parameter", "mse_train"]
            ].rename(columns={"parameter": f"parameter_{size}",
                              "mse_train": f"loss_{size}"})
            merged = frame if merged is None else merged.merge(
                frame, on=["feature_1", "feature_2"], validate="one_to_one"
            )
        if len(merged) != 78:
            raise AssertionError(f"Expected 78 fitted pairs for {model}, got {len(merged)}.")
        for left, right in zip(grid_sizes, grid_sizes[1:]):
            if np.any(merged[f"loss_{right}"].to_numpy()
                      > merged[f"loss_{left}"].to_numpy() + 1e-12):
                raise AssertionError(f"Training loss increased for an individual pair: {model}.")
            parameter_changes.append({
                "scope": "pairs", "model": model, "from_grid": left, "to_grid": right,
                "max_abs_parameter_change": float(
                    np.max(np.abs(merged[f"parameter_{right}"]-merged[f"parameter_{left}"]))
                ),
                "max_training_loss_improvement": float(
                    np.max(merged[f"loss_{left}"]-merged[f"loss_{right}"])
                ),
            })

    triad_keys = ["feature_1", "feature_2", "feature_3"]
    for model, parameter_column in (
        ("LHC_trojke", "LHC_lambda_fit"),
        ("Frank_trojke", "Frank_calibration_coordinate_fit"),
        ("SS_trojke", "SS_calibration_coordinate_fit"),
    ):
        merged = None
        for size in grid_sizes:
            frame = triad_runs[size][
                triad_keys + [parameter_column, "mse_train_"+model]
            ].rename(columns={parameter_column: f"parameter_{size}",
                              "mse_train_"+model: f"loss_{size}"})
            merged = frame if merged is None else merged.merge(
                frame, on=triad_keys, validate="one_to_one"
            )
        if len(merged) != 286:
            raise AssertionError(f"Expected 286 fitted triads for {model}, got {len(merged)}.")
        for left, right in zip(grid_sizes, grid_sizes[1:]):
            if np.any(merged[f"loss_{right}"].to_numpy()
                      > merged[f"loss_{left}"].to_numpy() + 1e-12):
                raise AssertionError(f"Training loss increased for an individual triad: {model}.")
            parameter_changes.append({
                "scope": "triads", "model": model, "from_grid": left, "to_grid": right,
                "max_abs_parameter_change": float(
                    np.max(np.abs(merged[f"parameter_{right}"]-merged[f"parameter_{left}"]))
                ),
                "max_training_loss_improvement": float(
                    np.max(merged[f"loss_{left}"]-merged[f"loss_{right}"])
                ),
            })

    changes = pd.DataFrame(parameter_changes)
    if write:
        summary.to_csv(OUT / "optimizer_grid_convergence.csv", index=False,
                       float_format="%.12g")
        changes.to_csv(OUT / "optimizer_grid_parameter_changes.csv", index=False,
                       float_format="%.12g")
    return summary, changes


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=2026)
    args = parser.parse_args()
    summary, changes = run(seed=args.seed)
    print(summary.to_string(index=False))
    print("\nParameter sensitivity")
    print(changes.to_string(index=False))
