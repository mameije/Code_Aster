#!/usr/bin/env python3
"""Prepare or run elastic HEB 200 POU_D_EM multifiber verification.

Only the multifiber model is retained in this example. The selected
material law is configured in parameters.json; ELAS is the only FE
law implemented so far. Nonelastic selections fail explicitly.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def positive_number(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a positive finite number")
    result = float(value)
    if not math.isfinite(result) or result <= 0:
        raise ValueError(f"{name} must be a positive finite number")
    return result


def load_parameters() -> dict:
    data = json.loads((ROOT/"parameters.json").read_text(encoding="utf-8"))
    if data.get("units") != "MN-m-s":
        raise ValueError("The supported unit system is MN-m-s")

    section = data["section"]
    for key in ("area_m2", "Iy_m4", "Iz_m4", "Jx_m4"):
        positive_number(section[key], "section."+key)
    if section.get("buckling_axis") not in ("weak", "strong"):
        raise ValueError("section.buckling_axis must be weak or strong")

    geometry = data["geometry"]
    positive_number(geometry["effective_slenderness"], "geometry.effective_slenderness")
    positive_number(geometry["effective_length_factor"], "geometry.effective_length_factor")
    if geometry["end_conditions"] != "pinned-pinned" or geometry["effective_length_factor"] != 1:
        raise ValueError("Current elastic reference requires pinned-pinned with K=1")

    material = data["material"]
    positive_number(material["E_MN_m2"], "material.E_MN_m2")
    nu = material["nu"]
    if isinstance(nu, bool) or not isinstance(nu, (float, int)) or not math.isfinite(nu) or not -1 < nu < 0.5:
        raise ValueError("material.nu must be between -1 and 0.5")

    counts = data.get("mesh_element_counts")
    if not isinstance(counts, list) or not counts or any(type(n) is not int or n < 2 for n in counts):
        raise ValueError("mesh_element_counts must be a nonempty list of integers >= 2")
    if len(counts) != len(set(counts)):
        raise ValueError("mesh_element_counts must contain distinct element counts")

    resources = data.get("solver_resources", {})
    for key in ("ncpus", "mpi_nbcpu", "memory_limit_MB", "time_limit_s"):
        if type(resources.get(key)) is not int or resources[key] < 1:
            raise ValueError(f"solver_resources.{key} must be a positive integer")

    # Shape and quadrature counts are further validated by fiber_section.make_fibers().
    if not isinstance(data.get("fiber_section"), dict):
        raise ValueError("Missing fiber_section settings")
    if not isinstance(data.get("fiber_elastic"), dict):
        raise ValueError("Missing fiber_elastic load settings")
    return data


def column_length(data: dict) -> float:
    """Compute the physical length for a selected principal-axis slenderness."""
    s, g = data["section"], data["geometry"]
    inertia = min(s["Iy_m4"], s["Iz_m4"]) if s["buckling_axis"] == "weak" else max(s["Iy_m4"], s["Iz_m4"])
    radius = math.sqrt(inertia / s["area_m2"])
    return g["effective_slenderness"] * radius / g["effective_length_factor"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("fiber",), default="fiber",
                        help="Elastic multifiber verification (only implemented stage)")
    parser.add_argument("--material", default=None,
                        help="Fiber material choice (currently elastic only; default from parameters.json)")
    parser.add_argument("--mesh-index", type=int, default=None,
                        help="1-based index into mesh_element_counts; omitted runs all configured meshes")
    parser.add_argument("--prepare-only", action="store_true",
                        help="Prepare the input files without running Code_Aster")
    parser.add_argument("--aster", default="run_aster",
                        help="Code_Aster launcher (default: run_aster)")
    args = parser.parse_args()
    data = load_parameters()
    selected = data["material"]["selected"] if args.material is None else args.material
    if selected != "elastic":
        parser.error(f"Material {selected!r} is not yet implemented for POU_D_EM; only elastic is available")
    counts = data["mesh_element_counts"]
    if args.mesh_index is not None and not 1 <= args.mesh_index <= len(counts):
        parser.error(f"--mesh-index must be between 1 and {len(counts)}")

    from fiber_elastic import run_fiber
    run_fiber(data, args.mesh_index, args.prepare_only, args.aster, column_length(data))


if __name__ == "__main__":
    main()
