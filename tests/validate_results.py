#!/usr/bin/env python3
"""Validate the schema and metadata of the generated inverse-iteration CSV files."""

from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

HEADER = [
    "experiment",
    "repeat",
    "epsilon",
    "q",
    "normalization",
    "iteration",
    "lambda_est",
    "lambda_exact",
    "lambda_error",
    "residual_abs",
    "residual_rel",
    "vector_norm",
    "stop_reason",
]

FILES = {
    "experiment_1_accuracy.csv": 1,
    "experiment_2_separation.csv": 2,
    "experiment_3_normalization.csv": 3,
}

VALID_STOP_REASONS = {
    "residual_tol",
    "max_iter",
    "lu_failure",
    "zero_vector",
    "nonfinite",
    "invalid_input",
}

# Experiment 1: epsilon = 10^p, p = -1, -2, ..., -16.
EPSILON_1 = [10.0 ** p for p in range(-1, -17, -1)]
# Experiment 2: q = k / 10, k = 1, 2, ..., 9.
Q_2 = [k / 10.0 for k in range(1, 10)]
LAMBDA_2 = 0.1


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def close(actual: float, expected: float, *, rel: float = 1e-11, abs_: float = 1e-14) -> bool:
    return math.isclose(actual, expected, rel_tol=rel, abs_tol=abs_)


def validate_file(path: Path, expected_experiment: int) -> int:
    with path.open("r", newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        require(reader.fieldnames == HEADER,
                f"{path.name}: header does not match the 13-column schema: {reader.fieldnames}")

        grouped: dict[tuple[int, int], list[dict[str, str]]] = defaultdict(list)
        row_count = 0
        for line_number, row in enumerate(reader, start=2):
            row_count += 1
            require(None not in row and all(value is not None for value in row.values()),
                    f"{path.name}:{line_number}: row has missing or extra CSV fields")
            require(len(row) == len(HEADER),
                    f"{path.name}:{line_number}: expected 13 values, found {len(row)}")

            experiment = int(row["experiment"])
            repeat = int(row["repeat"])
            iteration = int(row["iteration"])
            require(experiment == expected_experiment,
                    f"{path.name}:{line_number}: wrong experiment number {experiment}")
            require(repeat > 0 and iteration >= 0,
                    f"{path.name}:{line_number}: repeat must be positive and iteration non-negative")

            epsilon = float(row["epsilon"])
            q = float(row["q"])
            normalization = int(row["normalization"])
            require(math.isfinite(epsilon) and epsilon > 0.0,
                    f"{path.name}:{line_number}: invalid epsilon")
            require(math.isfinite(q) and 0.0 < q < 1.0,
                    f"{path.name}:{line_number}: invalid q")
            require(normalization in (0, 1),
                    f"{path.name}:{line_number}: normalization must be 0 or 1")

            reason = row["stop_reason"]
            require(reason in VALID_STOP_REASONS,
                    f"{path.name}:{line_number}: unknown or non-terminal stop_reason {reason!r}")

            lambda_est = float(row["lambda_est"])
            lambda_exact = float(row["lambda_exact"])
            lambda_error = float(row["lambda_error"])
            residual_abs = float(row["residual_abs"])
            residual_rel = float(row["residual_rel"])
            vector_norm = float(row["vector_norm"])
            require(math.isfinite(lambda_exact),
                    f"{path.name}:{line_number}: lambda_exact must be finite")

            if iteration == 0:
                # Method stopped before producing an approximation (e.g. invalid
                # input or LU failure on the first step). The metadata and stop
                # reason are still recorded; result fields remain NaN.
                require(reason in {"lu_failure", "zero_vector", "nonfinite", "invalid_input"},
                        f"{path.name}:{line_number}: iteration=0 is incompatible with {reason}")
                require(all(math.isnan(value) for value in
                            [lambda_est, lambda_error, residual_abs, residual_rel, vector_norm]),
                        f"{path.name}:{line_number}: unavailable result values must be NaN")
            else:
                numeric_values = [lambda_est, lambda_error,
                                  residual_abs, residual_rel, vector_norm]
                require(all(math.isfinite(value) for value in numeric_values),
                        f"{path.name}:{line_number}: non-finite numeric result after an iteration")
                require(close(lambda_error, abs(lambda_est - lambda_exact), rel=1e-8, abs_=1e-14),
                        f"{path.name}:{line_number}: lambda_error is inconsistent with lambda_est/lambda_exact")
                require(residual_abs >= 0.0 and residual_rel >= 0.0 and vector_norm > 0.0,
                        f"{path.name}:{line_number}: invalid residual or vector norm")

            grouped[(experiment, repeat)].append(row)

        require(row_count > 0, f"{path.name}: no experiment rows")

    expected_repeats = {1: 16, 2: 9, 3: 2}[expected_experiment]
    require(len(grouped) == expected_repeats,
            f"{path.name}: expected {expected_repeats} result rows/runs, found {len(grouped)}")
    require(row_count == expected_repeats,
            f"{path.name}: expected exactly one result row per run ({expected_repeats}), found {row_count}")

    for (_, repeat), rows in grouped.items():
        require(len(rows) == 1,
                f"{path.name}: repeat {repeat} has {len(rows)} rows; expected one final result row")
        final = rows[0]
        require(final["stop_reason"] != "running",
                f"{path.name}: repeat {repeat} has a non-terminal result")

        epsilons = {float(row["epsilon"]) for row in rows}
        qs = {float(row["q"]) for row in rows}
        normalizations = {int(row["normalization"]) for row in rows}
        require(len(epsilons) == len(qs) == len(normalizations) == 1,
                f"{path.name}: metadata changes within repeat {repeat}")

        epsilon = next(iter(epsilons))
        q = next(iter(qs))
        normalization = next(iter(normalizations))
        if expected_experiment == 1:
            expected_q = 1.0 / 3.0
            require(close(epsilon, EPSILON_1[repeat - 1]) and close(q, expected_q)
                    and normalization == 1,
                    f"{path.name}: incorrect epsilon/q/normalization for repeat {repeat}")
        elif expected_experiment == 2:
            expected_q = Q_2[repeat - 1]
            require(close(epsilon, 1e-10) and close(q, expected_q)
                    and normalization == 1,
                    f"{path.name}: incorrect epsilon/q/normalization for repeat {repeat}")
        else:
            expected_q = 0.2
            require(close(epsilon, 1e-10) and close(q, expected_q)
                    and normalization == (1 if repeat == 1 else 0),
                    f"{path.name}: incorrect epsilon/q/normalization for repeat {repeat}")

        # lambda_1 = q * lambda_2, where lambda_2 = 0.1 is fixed.
        lambda_exact = float(rows[0]["lambda_exact"])
        require(close(lambda_exact, LAMBDA_2 * expected_q, rel=1e-12, abs_=1e-14),
                f"{path.name}: lambda_exact is inconsistent with q for repeat {repeat}")
        require(0.0 < lambda_exact < LAMBDA_2 < 1.0,
                f"{path.name}: the two smallest eigenvalues are outside the required range/order")

    print(f"OK: {path.name}: {row_count} final-result rows, {expected_repeats} completed runs")
    return row_count


def main() -> int:
    data_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("Data")
    total_rows = 0
    for filename, experiment in FILES.items():
        path = data_dir / filename
        require(path.is_file(), f"missing result file: {path}")
        total_rows += validate_file(path, experiment)
    print(f"CSV validation passed: {total_rows} data rows checked")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (AssertionError, OSError, ValueError, KeyError) as error:
        print(f"CSV validation failed: {error}", file=sys.stderr)
        raise SystemExit(1)
