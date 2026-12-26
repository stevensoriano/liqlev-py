"""Parallel parameter sweeps."""

from __future__ import annotations

import itertools
import os
import warnings
from collections.abc import Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import pandas as pd

from .case import build_case, from_si
from .solver import LiqlevWarning, simulate


def _run_point(inputs: dict[str, Any]) -> dict[str, Any]:
    try:
        with warnings.catch_warnings():
            # The table carries stop_reason and unconverged_steps for every point.
            warnings.simplefilter("ignore", LiqlevWarning)
            case = build_case(**from_si(inputs))
            result = simulate(case)
    except (TypeError, ValueError) as exc:
        return {"error": str(exc) or type(exc).__name__}
    row = result.summary()
    row["initial_height_ft"] = case.liquid_height_ft
    row["tank_top_ft"] = case.tank_height_ft
    row["peak_rise_ft"] = result.peak_height_ft - case.liquid_height_ft
    row["error"] = ""
    return row


def run_sweep(
    base: Mapping[str, Any],
    grid: Mapping[str, Sequence[Any]],
    workers: int | None = None,
) -> pd.DataFrame:
    """Run every combination of the grid values.

    ``base`` holds the inputs of :func:`liqlev.build_case` that stay fixed and
    ``grid`` maps input names to the values to try. The table has one row per
    combination, in grid order with the last name changing fastest. A point that
    cannot run gets its message in the ``error`` column and does not stop the
    others. ``workers=1`` runs in this process; the default uses all but one CPU.

    On Windows and macOS a script that calls this with more than one worker needs
    the usual ``if __name__ == "__main__":`` guard.
    """
    if not grid:
        raise ValueError("grid must name at least one input")
    names = list(grid)
    values = [list(grid[name]) for name in names]
    if any(len(item) == 0 for item in values):
        raise ValueError("every grid input needs at least one value")
    repeated = sorted(set(names) & set(base))
    if repeated:
        raise ValueError(f"given in both base and grid: {', '.join(repeated)}")
    if workers is None:
        workers = max(1, (os.cpu_count() or 2) - 1)
    if workers < 1:
        raise ValueError("workers must be at least 1")

    points = [dict(zip(names, combination)) for combination in itertools.product(*values)]
    jobs = [{**base, **point} for point in points]
    workers = min(workers, len(jobs), 61 if os.name == "nt" else len(jobs))
    if workers == 1:
        rows = [_run_point(job) for job in jobs]
    else:
        chunk = max(1, len(jobs) // (4 * workers))
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(_run_point, jobs, chunksize=chunk))
    return pd.concat([pd.DataFrame(points), pd.DataFrame(rows)], axis=1)
