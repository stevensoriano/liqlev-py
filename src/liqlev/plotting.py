"""Plots of runs and sweeps. Each function returns a Matplotlib figure."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from .solver import Result

COLORS = ("#2a78d6", "#eb6834", "#1baf7a", "#4a3aa7", "#e87ba4", "#8a6d00")
LABELS = {
    "diameter_ft": "Tank diameter (ft)",
    "liquid_height_ft": "Initial liquid height (ft)",
    "tank_height_ft": "Tank height (ft)",
    "fill_fraction": "Initial fill fraction",
    "vent_rate_lbm_s": "Vent rate (lbm/s)",
    "gravity_g": "Gravity (g)",
    "peak_level_rise": "Peak level rise, $\\Delta h/h_0$",
    "peak_rise_ft": "Peak level rise (ft)",
    "time_of_peak_s": "Time of peak (s)",
    "final_pressure_psia": "Final pressure (psia)",
}


def _new_axes(size: tuple[float, float] = (7.0, 4.6)):
    figure = Figure(figsize=size, layout="constrained")
    axes = figure.add_subplot()
    axes.spines[["top", "right"]].set_visible(False)
    return figure, axes


def plot_level_rise(
    results: Mapping[str, Result],
    reference: Mapping[str, tuple[Sequence[float], Sequence[float]]] | None = None,
    reference_label: str = "reference",
) -> Figure:
    """Level rise against time. Reference points use the color of the same label."""
    figure, axes = _new_axes()
    for color, (label, result) in zip(_cycle(len(results)), results.items()):
        times = np.concatenate(([result.case.start_time_s], result.history["time_s"]))
        rise = np.concatenate(([0.0], result.history["level_rise"]))
        axes.plot(times, rise, color=color, linewidth=2.0, label=label)
        if reference and label in reference:
            axes.plot(
                *reference[label], linestyle="none", marker="o", markersize=5.0,
                markerfacecolor="white", markeredgecolor=color, markeredgewidth=1.3,
                label=f"{label}, {reference_label}",
            )
    axes.set_xlabel("Time (s)")
    axes.set_ylabel(LABELS["peak_level_rise"].replace("Peak level", "Level"))
    axes.set_xlim(left=0.0)
    axes.legend(frameon=False)
    return figure


def plot_sweep_lines(
    table: pd.DataFrame, x: str, value: str = "peak_level_rise", group: str | None = None
) -> Figure:
    """One line of value against x for each entry of the group column."""
    figure, axes = _new_axes()
    good = table[table["error"] == ""]
    _require_single(good, [x] if group is None else [x, group])
    groups = [(None, good)] if group is None else list(good.groupby(group, sort=False))
    for color, (name, part) in zip(_cycle(len(groups)), groups):
        part = part.sort_values(x)
        text = None
        if group is not None:
            shown = f"{name:g}" if isinstance(name, (int, float)) else str(name)
            text = f"{LABELS.get(group, group)}: {shown}"
        axes.plot(part[x], part[value], color=color, linewidth=2.0, marker="o", label=text)
    if x == "gravity_g":
        axes.set_xscale("log")
    axes.set_xlabel(LABELS.get(x, x))
    axes.set_ylabel(LABELS.get(value, value))
    if group is not None:
        axes.legend(frameon=False)
    return figure


def plot_sweep_contour(
    table: pd.DataFrame, x: str, y: str, value: str = "peak_level_rise"
) -> Figure:
    """Filled contours of value over two swept inputs. Tanks that fill are hatched."""
    good = table[table["error"] == ""]
    _require_single(good, [x, y])
    surface = good.pivot(index=y, columns=x, values=value)
    if min(surface.shape) < 2:
        raise ValueError("a contour plot needs at least two values of each input")
    figure, axes = _new_axes((7.0, 5.2))
    filled = axes.contourf(surface.columns, surface.index, surface.values, levels=14, cmap="Blues")
    lines = axes.contour(
        surface.columns, surface.index, surface.values, levels=7, colors="black", linewidths=0.8
    )
    axes.clabel(lines, fontsize=9)
    full = good.assign(full=(good["stop_reason"] == "tank_full").astype(float))
    if full["full"].any():
        axes.contourf(
            surface.columns, surface.index,
            full.pivot(index=y, columns=x, values="full").values,
            levels=[0.5, 1.5], colors="none", hatches=["//"],
        )
    for name, setter in ((x, axes.set_xscale), (y, axes.set_yscale)):
        if name == "gravity_g":
            setter("log")
    axes.set_xlabel(LABELS.get(x, x))
    axes.set_ylabel(LABELS.get(y, y))
    figure.colorbar(filled, label=LABELS.get(value, value))
    return figure


def _cycle(count: int) -> list[str]:
    return [COLORS[index % len(COLORS)] for index in range(count)]


def _require_single(table: pd.DataFrame, names: list[str]) -> None:
    if table.empty:
        raise ValueError("no point of the sweep ran")
    if table.duplicated(names).any():
        raise ValueError(f"filter the table so that each {' and '.join(names)} appears once")
