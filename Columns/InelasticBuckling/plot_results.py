#!/usr/bin/env python3
"""Regenerate analytical SVG figures from existing results; no solver calls.

Matplotlib is imported only when the figures stage is requested. All numeric
inputs originate in parameters.json and preflight output, never in this module.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"


def draw_figures(data: dict, materials: tuple[str, ...]) -> None:
    """Plot monotonic material laws and analytical reference loads.

    Missing or incomplete inputs are errors; this stage does not regenerate
    preflight files, silently substitute defaults, or delete any results.
    """
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError("Figures require Matplotlib in the Python environment") from exc

    selected = set(materials)
    refs = {}
    for name in selected:
        source = RESULTS / f"{name}_reference.json"
        if not source.exists():
            raise FileNotFoundError(f"Missing {source}; run --stage preflight --material {name}")
        refs[name] = json.loads(source.read_text(encoding="utf-8"))
        if refs[name].get("material") != name:
            raise ValueError(f"Reference file material mismatch: {source}")
    stress = data["material"]["reference_stress_MN_m2"]
    modulus = data["material"]["E_MN_m2"]
    elastic_max = 1.6 * stress

    fig, ax = plt.subplots(figsize=(6.6, 4.7))
    if "elastic" in selected:
        x = [i * elastic_max / (modulus * 300) for i in range(301)]
        ax.plot(x, [modulus * value for value in x], label="Linear elastic", ls="--")
    if "rounded_steel" in selected:
        curve_path = RESULTS / "rounded_steel_traction.csv"
        if not curve_path.exists():
            raise FileNotFoundError(f"Missing {curve_path}; run --stage preflight")
        with curve_path.open(newline="", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        if not rows:
            raise ValueError(f"Empty traction table: {curve_path}")
        eps = [float(row["total_strain"]) for row in rows]
        sigma = [float(row["stress_MN_m2"]) for row in rows]
        if not all(math.isfinite(v) for v in eps + sigma):
            raise ValueError("Nonfinite values in traction table")
        ax.plot(eps, sigma, label="Rounded steel (tabulated)")
    ax.set_xlabel("Total axial strain")
    ax.set_ylabel(r"Stress magnitude (MN/m$^2$)")
    ax.grid(True, linewidth=0.4, alpha=0.6)
    ax.legend()
    fig.tight_layout()
    path = RESULTS / "material_comparison.svg"
    fig.savefig(path)
    plt.close(fig)
    print(f"FIGURE: {path}")

    fig, ax = plt.subplots(figsize=(6.6, 4.7))
    names = list(materials)
    values = [float(refs[name]["tangent_bifurcation_load_MN"]) for name in names]
    bars = ax.bar(names, values)
    for bar, value in zip(bars, values):
        ax.text(bar.get_x()+bar.get_width()/2, value, f"{value:.3f}",
                ha="center", va="bottom")
    ax.set_ylabel("Analytical tangent-modulus load (MN)")
    ax.set_title("Pinned-pinned column — L/r = {:.0f}".format(
        next(iter(refs.values()))["geometry"]["slenderness"]))
    ax.set_ylim(0, max(values) * 1.15)
    ax.grid(True, axis="y", linewidth=0.4, alpha=0.6)
    fig.tight_layout()
    path = RESULTS / "analytical_loads.svg"
    fig.savefig(path)
    plt.close(fig)
    print(f"FIGURE: {path}")



def draw_lba_convergence() -> None:
    """Plot elastic FE buckling convergence if matching numerical data exist.

    This is non-destructive postprocessing: no Code_Aster call is made,
    and missing or insufficient LBA data are reported without fake values.
    """
    source = RESULTS/"lba"/"convergence.csv"
    if not source.is_file():
        print("LBA FIGURE: no completed numerical LBA data; skipped")
        return
    with source.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) < 2:
        print("LBA FIGURE: at least two completed meshes required; skipped")
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = [float(row["actual_size_m"]) for row in rows]
    first_global = [float(row["first_global_critical_load_MN"]) for row in rows]
    euler_candidate = [float(row["Euler_candidate_load_MN"]) for row in rows]
    euler = float(rows[0]["Euler_load_MN"])
    fig, ax = plt.subplots(figsize=(6.6, 4.7))
    ax.plot(x, first_global, "o-", label="First global buckling eigenvalue")
    ax.plot(x, euler_candidate, "s-", label="Euler-nearest mode (shape not yet verified)")
    ax.axhline(euler, ls="--", label="Elastic Euler reference")
    ax.set_xlabel("Actual beam-element size (m)")
    ax.set_ylabel("First critical load (MN)")
    ax.grid(True, linewidth=0.4, alpha=0.6)
    ax.legend()
    fig.tight_layout()
    destination = source.with_suffix(".svg")
    fig.savefig(destination)
    plt.close(fig)
    print(f"LBA FIGURE: {destination}")
