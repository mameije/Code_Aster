#!/usr/bin/env python3
"""Prepare and run the elastic LA/LBA example for a channel column.

Examples:
    python3 run.py --stage lba --mesh-index 3 --prepare-only
    python3 run.py --stage lba --mesh-index 3
    python3 run.py --stage lba
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile

from generate_mesh import generate_mesh

ROOT = Path(__file__).resolve().parent
STEM = "Column_LA_LBA"


def parameters() -> dict:
    p = json.loads((ROOT / "parameters.json").read_text(encoding="utf-8"))
    if p["units"] != "MN-m-s":
        raise ValueError("Use MN-m-s units")
    g, m = p["geometry"], p["material"]
    for key in ("length_m", "flange_width_m", "web_half_height_m",
                "flange_thickness_m", "web_thickness_m",
                "end_plate_thickness_ratio_to_web"):
        x = float(g[key])
        if not math.isfinite(x) or x <= 0.:
            raise ValueError("Invalid geometry: " + key)
    if g["flange_thickness_m"] >= g["web_half_height_m"]:
        raise ValueError("Flange thickness is too large")
    if g["web_thickness_m"] >= g["flange_width_m"]:
        raise ValueError("Web thickness is too large")
    if not (0. < float(m["E_MN_m2"]) < math.inf and
            -1. < float(m["nu"]) < .5):
        raise ValueError("Invalid elastic material")
    if not (0. < float(p["reference_force_MN"]) < math.inf):
        raise ValueError("Reference compression must be positive")
    if type(p["lba_num_modes"]) is not int or p["lba_num_modes"] < 1:
        raise ValueError("lba_num_modes must be a positive integer")
    sizes = p["mesh"]["element_sizes_m"]
    if not isinstance(sizes, list) or not sizes or any(
            type(s) not in (int, float) or not math.isfinite(s) or s <= 0.
            for s in sizes):
        raise ValueError("Provide a list of positive element sizes in m")
    for key in ("ncpus", "mpi_nbcpu", "memory_limit_MB", "time_limit_s"):
        if type(p["resources"][key]) is not int or p["resources"][key] < 1:
            raise ValueError("Invalid resource: " + key)
    return p


def prepare(p: dict, index: int) -> Path:
    """Prepare in a temporary folder before replacing an old case."""
    destination = ROOT / "results" / "lba" / f"M{index:02d}"
    if destination.is_symlink():
        raise RuntimeError("Refusing to overwrite a symbolic link")
    destination.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(
        prefix=f".{destination.name}.prepare-", dir=destination.parent))
    try:
        size = float(p["mesh"]["element_sizes_m"][index - 1])
        stats = generate_mesh(staging / "shell.mail", p["geometry"], size)
        case = {
            "E_MN_m2": float(p["material"]["E_MN_m2"]),
            "nu": float(p["material"]["nu"]),
            "flange_thickness_m": float(p["geometry"]["flange_thickness_m"]),
            "web_thickness_m": float(p["geometry"]["web_thickness_m"]),
            "end_plate_thickness_m": stats["end_plate_thickness_m"],
            "section_area_m2": stats["section_area_m2"],
            "reference_force_MN": float(p["reference_force_MN"]),
            "lba_num_modes": int(p["lba_num_modes"]),
            "centroid_y_m": stats["centroid_y_m"],
        }
        (staging / "case.json").write_text(
            json.dumps(case, indent=2) + "\n", encoding="utf-8")
        (staging / "mesh.json").write_text(
            json.dumps(stats, indent=2) + "\n", encoding="utf-8")
        shutil.copy2(ROOT / (STEM + ".comm"), staging / (STEM + ".comm"))
        r = p["resources"]
        export = (
            f"P time_limit {r['time_limit_s']}\n"
            f"P memory_limit {r['memory_limit_MB']}\n"
            f"P ncpus {r['ncpus']}\n"
            f"P mpi_nbcpu {r['mpi_nbcpu']}\n"
            f"F comm {STEM}.comm D 1\n"
            f"F mess {STEM}.mess R 6\n"
            "F rmed Column_LA.med R 80\n"
            "F rmed Column_LBA.med R 81\n"
        )
        (staging / (STEM + ".export")).write_text(
            export, encoding="utf-8")
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise

    previous = None
    try:
        if destination.exists():
            previous = Path(tempfile.mkdtemp(
                prefix=f".{destination.name}.previous-", dir=destination.parent))
            previous.rmdir()
            destination.rename(previous)
        staging.rename(destination)
    except Exception:
        if previous is not None and previous.exists() and not destination.exists():
            previous.rename(destination)
        shutil.rmtree(staging, ignore_errors=True)
        raise
    if previous is not None:
        shutil.rmtree(previous)
    print(f"PREPARED: M{index:02d} | size={size:g} m | "
          f"{stats['num_quad9']} QUAD9 | {stats['num_nodes']} nodes | "
          f"centroid Y={stats['centroid_y_m']:.8g} m")
    return destination


def execute(folder: Path, solver: str) -> None:
    with (folder / "run_aster.log").open("w", encoding="utf-8") as log:
        result = subprocess.run([solver, STEM + ".export"], cwd=folder,
                                stdout=log, stderr=subprocess.STDOUT,
                                check=False)
    if result.returncode:
        raise RuntimeError(f"Code_Aster failed in {folder}; see run_aster.log")
    for name in ("Column_LBA_modes.csv", "Column_LA_stress.csv"):
        if not (folder / name).is_file():
            raise RuntimeError("Expected output missing: " + str(folder / name))
    print("COMPLETED:", folder)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("lba",), default="lba")
    parser.add_argument("--mesh-index", type=int, default=None,
                        help="1-based index of mesh.element_sizes_m")
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--aster", default="run_aster")
    args = parser.parse_args()
    p = parameters()
    indexes = ([args.mesh_index] if args.mesh_index is not None
               else range(1, len(p["mesh"]["element_sizes_m"]) + 1))
    for index in indexes:
        if not 1 <= index <= len(p["mesh"]["element_sizes_m"]):
            parser.error("--mesh-index is outside the configured mesh list")
        folder = prepare(p, index)
        if not args.prepare_only:
            execute(folder, args.aster)


if __name__ == "__main__":
    main()