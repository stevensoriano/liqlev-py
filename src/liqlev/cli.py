"""Command line: liqlev as203 | run | sweep."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from . import __version__
from .case import build_case, from_si
from .cases.as203 import GRAVITY_G, TIME_STEP_S, VENT_RATES_LBM_S, as203_case
from .solver import Result, simulate
from .sweep import run_sweep


def _read_json(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"{path} must hold a JSON object")
    return data


def _print_summary(result: Result) -> None:
    for name, value in result.summary().items():
        print(f"{name:22s} {value:.6g}" if isinstance(value, float) else f"{name:22s} {value}")


def _save_figure(figure: Any, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=200)
    print(f"wrote {path}")


def _save_table(table: Any, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, index=False)
    print(f"wrote {path}")


def _as203(options: argparse.Namespace) -> int:
    results = {
        f"{rate:g} lbm/s": simulate(
            as203_case(rate, gravity_g=options.gravity_g, time_step_s=options.time_step)
        )
        for rate in options.vent_rate
    }
    print("vent rate     peak rise  time of peak (s)  final pressure (psia)")
    for label, result in results.items():
        print(
            f"{label:12s}  {result.peak_level_rise:9.4f}  {result.time_of_peak_s:16.0f}"
            f"  {result.history['pressure_psia'].iloc[-1]:21.3f}"
        )
    if options.out:
        for rate, result in zip(options.vent_rate, results.values()):
            _save_table(result.history, options.out / f"as203_{rate:g}_lbm_s.csv")
    if options.plot:
        from .plotting import plot_level_rise

        _save_figure(plot_level_rise(results), options.plot)
    return 0


def _run(options: argparse.Namespace) -> int:
    result = simulate(build_case(**from_si(_read_json(options.case))))
    _print_summary(result)
    if options.out:
        _save_table(result.history, options.out)
    if options.plot:
        from .plotting import plot_level_rise

        _save_figure(plot_level_rise({result.case.title or options.case.stem: result}), options.plot)
    return 0


def _sweep(options: argparse.Namespace) -> int:
    config = _read_json(options.config)
    unknown = set(config) - {"base", "grid"}
    if unknown or "grid" not in config:
        raise ValueError('a sweep file holds "base" and "grid" only')
    if options.contour and len(config["grid"]) != 2:
        raise ValueError("--contour needs a grid with exactly two inputs")
    if options.lines and len(config["grid"]) > 2:
        raise ValueError("--lines needs a grid with one or two inputs")
    table = run_sweep(config.get("base", {}), config["grid"], options.workers)
    _save_table(table, options.out)
    failed = int((table["error"] != "").sum())
    print(f"{len(table)} points, {failed} with errors")
    if failed == len(table):
        print(f"first error: {table['error'].iloc[0]}", file=sys.stderr)
        return 1
    names = list(config["grid"])
    if options.contour:
        from .plotting import plot_sweep_contour

        _save_figure(plot_sweep_contour(table, *names), options.contour)
    if options.lines:
        from .plotting import plot_sweep_lines

        group = names[1] if len(names) == 2 else None
        _save_figure(plot_sweep_lines(table, names[0], group=group), options.lines)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="liqlev", description="Liquid level rise in a tank that vents in low gravity."
    )
    parser.add_argument("--version", action="version", version=f"liqlev {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)

    as203 = commands.add_parser("as203", help="run the Saturn AS-203 cases of the report")
    as203.add_argument(
        "--vent-rate", type=float, nargs="+", default=list(VENT_RATES_LBM_S), help="lbm/s"
    )
    as203.add_argument("--gravity-g", type=float, default=GRAVITY_G, help="multiples of g")
    as203.add_argument("--time-step", type=float, default=TIME_STEP_S, help="s")
    as203.add_argument("--out", type=Path, help="folder for the histories (CSV)")
    as203.add_argument("--plot", type=Path, help="figure file, for example rise.png")
    as203.set_defaults(action=_as203)

    run = commands.add_parser("run", help="run one case from a JSON file")
    run.add_argument("case", type=Path)
    run.add_argument("--out", type=Path, help="history file (CSV)")
    run.add_argument("--plot", type=Path, help="figure file")
    run.set_defaults(action=_run)

    sweep = commands.add_parser("sweep", help="run a grid of cases from a JSON file")
    sweep.add_argument("config", type=Path)
    sweep.add_argument("--out", type=Path, required=True, help="result table (CSV)")
    sweep.add_argument("--workers", type=int, help="processes; default is all but one CPU")
    sweep.add_argument("--contour", type=Path, help="contour figure of the peak level rise")
    sweep.add_argument("--lines", type=Path, help="line figure of the peak level rise")
    sweep.set_defaults(action=_sweep)
    return parser


def main(arguments: list[str] | None = None) -> int:
    options = build_parser().parse_args(arguments)
    try:
        return options.action(options)
    except (OSError, TypeError, ValueError) as exc:
        print(f"liqlev: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
