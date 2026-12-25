"""Stabilnost Wine rezultata na ponovljenim stratifikovanim holdout podelama.

Ponavljanja dele originalna opažanja i nisu nezavisni eksperimenti.
Zato se izlazi tretiraju deskriptivno, a ne kao osnova za naivni t-test.

Pokretanje iz korena repozitorijuma:
    python -m experiments.wine.podele [broj_podela]
"""
import sys
import json
import hashlib
import platform
import subprocess
from pathlib import Path
from itertools import combinations
from multiprocessing import Pool
from importlib.metadata import version, PackageNotFoundError

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from experiments.wine import run as W
from experiments.wine.trojke import podela, trojke

FEATURE_NAMES = tuple(W.load_wine().feature_names)

OUT = Path(__file__).resolve().parent


def parovi(seme, return_details=False, grid_size=1025):
    tr, te = podela(seme)
    red, detalji = [], []

    for i, j in combinations(range(13), 2):
        x, y, h, counts, _, _ = W.thresholds(tr, te, i, j)
        target = counts / len(te)
        rho = float(spearmanr(tr[:, i], tr[:, j]).statistic)
        group = "poz" if rho >= 0 else "neg"
        feature_i = FEATURE_NAMES[i]
        feature_j = FEATURE_NAMES[j]

        models = [("proizvod", np.nan, x*y, "none")]
        if rho >= 0:
            lam = float(np.clip(1.0-rho, 0.0, 1.0))
            models.append(("LHC_kor", lam, W.lhc(x, y, lam), "LHC_lambda"))
        else:
            # Spirmanov koeficijent mesavine (1-mu)P + mu W jednak je -mu.
            mu = float(np.clip(-rho, 0.0, 1.0))
            models.append(("PW_kor", mu, W.mix_PW(x, y, mu), "PW_mu"))

        for name, operator, bounds in (
            ("Frank", W.frank_log, (-64.0, 0.0) if rho >= 0 else (0.0, 64.0)),
            ("SS", W.schweizer_sklar, (-64.0, 0.0) if rho >= 0 else (0.0, 1.0)),
        ):
            z_corr = W.rank_parameter(operator, rho, bounds)
            z_fit = W.best_parameter(operator, x, y, h, bounds, grid_size=grid_size)

            for suffix, z in (("kor", z_corr), ("ucenje", z_fit)):
                model_name = name + "_" + suffix
                if name == "Frank":
                    parameter = float(np.exp(z))
                    parameter_type = "Frank_s"
                else:
                    parameter = float(z)
                    parameter_type = "Schweizer-Sklar_p"
                models.append((model_name, parameter,
                               operator(x, y, z), parameter_type))

        for model_name, parameter, prediction, parameter_type in models:
            error_pp = float(100*np.mean(np.abs(prediction-target)))
            red.append((group, model_name, error_pp))
            detalji.append({
                "seed": int(seme),
                "feature_1": feature_i,
                "feature_2": feature_j,
                "rho_train_spearman": rho,
                "correlation_group": group,
                "model": model_name,
                "parameter": parameter,
                "parameter_type": parameter_type,
                "mae_percentage_points": error_pp,
                "mse_train": float(np.mean((prediction-h)**2)),
                "n_train": int(len(tr)),
                "n_test": int(len(te)),
            })

    means = (pd.DataFrame(red, columns=["g", "m", "mae"])
             .groupby(["g", "m"]).mae.mean())
    details = pd.DataFrame(detalji)
    return (means, details) if return_details else means


def posao(seme):
    pair_means, pair_details = parovi(seme, return_details=True)
    triad_means, triad_details = trojke(seme, return_details=True)
    return pair_means, triad_means, pair_details, triad_details


def _package_version(name):
    try:
        return version(name)
    except PackageNotFoundError:
        return "not-installed"


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    if N < 1:
        raise ValueError("Number of splits must be at least 1.")

    seeds = list(range(N))
    with Pool() as pool:
        results = pool.map(posao, seeds, chunksize=1)

    pair_means = pd.concat([item[0] for item in results], axis=1).T
    triad_means = pd.concat([item[1] for item in results], axis=1).T
    pair_means.index = pd.Index(seeds, name="seed")
    triad_means.index = pd.Index(seeds, name="seed")

    # Preserve detailed records and tidy per-seed aggregates. This avoids CSVs
    # with pandas MultiIndex header rows, which are awkward to re-read reliably.
    pair_details = pd.concat([item[2] for item in results], ignore_index=True)
    triad_details = pd.concat([item[3] for item in results], ignore_index=True)

    pair_raw = (
        pair_details.groupby(
            ["seed", "correlation_group", "model"], as_index=False
        )
        .agg(
            mae_percentage_points=("mae_percentage_points", "mean"),
            n_pairs=("feature_1", "size"),
        )
        .sort_values(["seed", "correlation_group", "model"])
    )
    triad_value_columns = [
        column for column in triad_details.columns if column.startswith("mae_pp_")
    ]
    triad_raw = (
        triad_details.melt(
            id_vars=["seed", "feature_1", "feature_2", "feature_3"],
            value_vars=triad_value_columns,
            var_name="metric",
            value_name="mae_percentage_points",
        )
        .assign(model=lambda frame: frame["metric"].str.removeprefix("mae_pp_"))
        .groupby(["seed", "model"], as_index=False)
        .agg(
            mae_percentage_points=("mae_percentage_points", "mean"),
            n_triads=("feature_1", "size"),
        )
        .sort_values(["seed", "model"])
    )

    pair_raw.to_csv(OUT / "podele_parovi_sirovo.csv", index=False,
                    float_format="%.10g")
    triad_raw.to_csv(OUT / "podele_trojke_sirovo.csv", index=False,
                     float_format="%.10g")
    pair_details.to_csv(OUT / "podele_parovi_detaljno.csv", index=False,
                        float_format="%.10g")
    triad_details.to_csv(OUT / "podele_trojke_detaljno.csv", index=False,
                         float_format="%.10g")

    summaries = []
    for label, frame in (
        ("parovi poz", pair_means["poz"]),
        ("parovi neg", pair_means["neg"]),
        ("trojke", triad_means),
    ):
        summary = pd.DataFrame({
            "srednji MAE": frame.mean(),
            "sd": frame.std(ddof=1),
            "bolji od proizvoda (% podela)": 100*frame.lt(frame["proizvod"], axis=0).mean(),
            "najmanji MAE (% podela)": 100*frame.idxmin(axis=1).value_counts(
                normalize=True
            ).reindex(frame.columns).fillna(0),
        })
        print(f"\n{label}, {N} podela\n", summary.round(3).to_string())
        summaries.append(
            summary.rename_axis("model").reset_index().assign(grupa=label, podela=N)
        )

    pd.concat(summaries, ignore_index=True).to_csv(
        OUT / "podele.csv", index=False, float_format="%.8f"
    )

    try:
        git_commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=OUT.parents[1],
            text=True, stderr=subprocess.DEVNULL
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        git_commit = None

    wine = W.load_wine()
    dataset_digest = hashlib.sha256(
        np.asarray(wine.data, dtype="<f8").tobytes()
        + np.asarray(wine.target, dtype="<i8").tobytes()
    ).hexdigest()

    metadata = {
        "dataset": "sklearn.datasets.load_wine",
        "dataset_sha256_data_then_target": dataset_digest,
        "n_observations": 178,
        "n_features": 13,
        "n_splits": N,
        "seeds": seeds,
        "split": {
            "method": "train_test_split",
            "test_size": 0.30,
            "stratify": "Wine.target",
        },
        "threshold_quantiles": [0.25, 0.50, 0.75],
        "calibration": {
            "pairwise": "training Spearman rho or training intersection least-squares fit",
            "triads": "mean of three pairwise training Spearman coefficients; heuristic",
        },
        "fitting": {
            "method": "exhaustive minimization on a deterministic finite parameter grid",
            "base_grid_points": 1025,
            "additional_focus_interval": [-4.0, 4.0],
            "additional_focus_grid_points": 1025,
            "claim": "global minimum on the evaluated finite grid only; not a continuous-domain certificate",
            "tie_break": "smallest parameter",
        },
        "warning": (
            "Repeated holdout splits share observations and are not independent. "
            "Summaries are descriptive; do not use a naive t-test treating splits "
            "as independent experimental units."
        ),
        "python": platform.python_version(),
        "numpy": _package_version("numpy"),
        "scipy": _package_version("scipy"),
        "pandas": _package_version("pandas"),
        "scikit_learn": _package_version("scikit-learn"),
        "git_commit": git_commit,
    }
    (OUT / "podele_metadata.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
