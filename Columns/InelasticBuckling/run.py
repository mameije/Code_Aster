#!/usr/bin/env python3
"""Prepare or run the axial compression LA/LBA analysis.

Examples:
  python3 run.py --mesh-index 2 --prepare-only
  python3 run.py --mesh-index 2

Only parameters.json and Column_LA_LBA.comm are used.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess

from generate_mesh import generate_mesh


ROOT = Path(__file__).resolve().parent
STEM = "Column_LA_LBA"


def read_parameters() -> dict:
    """Validate inputs specific to the compression and buckling analysis."""
    p = json.loads((ROOT / "parameters.json").read_text(encoding="utf-8"))
    if p["units"] != "MN-m-s":
        raise ValueError("This example requires MN-m-s")
    g, material = p["geometry"], p["material"]
    for key in ("width_m", "height_m", "flange_thickness_m",
                "web_thickness_m", "length_m"):
        if not 0. < float(g[key]) < math.inf:
            raise ValueError("Invalid geometry parameter: " + key)
    ratio = float(g["end_plate_thickness_ratio_to_web"])
    if not 0. < ratio < math.inf:
        raise ValueError("End-plate thickness ratio must be positive and finite")
    if not (0. < float(material["E_MN_m2"]) < math.inf and
            -1. < float(material["nu"]) < 0.5):
        raise ValueError("Invalid elastic material")
    counts = p["mesh"]["axial_elements"]
    if not counts or any(type(n) is not int or n < 2 for n in counts):
        raise ValueError("mesh.axial_elements must contain integers >= 2")
    for key in ("flange_width_elements", "web_height_elements"):
        n = p["mesh"][key]
        if type(n) is not int or n < 2:
            raise ValueError("mesh." + key + " must be an integer >= 2")
    if type(p["lba_num_modes"]) is not int or p["lba_num_modes"] < 1:
        raise ValueError("lba_num_modes must be a positive integer")
    if not 0. < float(p["reference_force_MN"]) < math.inf:
        raise ValueError("Reference compression force must be positive and finite")
    for key in ("ncpus", "mpi_nbcpu", "memory_limit_MB", "time_limit_s"):
        if type(p["resources"][key]) is not int or p["resources"][key] < 1:
            raise ValueError("Invalid resource: " + key)
    return p


def section_references(p: dict) -> dict:
    """Area and Euler loads of the idealized three-plate I-section."""
    g = p["geometry"]
    b, h, tf, tw = (float(g[k]) for k in (
        "width_m", "height_m", "flange_thickness_m", "web_thickness_m"))
    length = float(g["length_m"])
    hw = h - tf
    zf = hw / 2.
    area = 2. * b * tf + tw * hw
    iy = 2. * (b * tf * zf**2 + b * tf**3 / 12.) + tw * hw**3 / 12.
    iz = 2. * tf * b**3 / 12. + hw * tw**3 / 12.
    e = float(p["material"]["E_MN_m2"])
    return {
        "length_m": length, "shell_area_m2": area,
        "shell_Iy_m4": iy, "shell_Iz_m4": iz,
        "Euler_weak_MN": math.pi**2 * e * min(iy, iz) / length**2,
        "Euler_strong_MN": math.pi**2 * e * max(iy, iz) / length**2,
    }


def prepare(p: dict, index: int) -> Path:
    """Generate the end-plated mesh and LA/LBA input files."""
    folder = ROOT / "results" / "lba" / f"M{index:02d}"
    if folder.is_symlink():
        raise RuntimeError("Refusing to replace a result symlink")
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)

    g = p["geometry"]
    refs = section_references(p)
    cap_thickness = (float(g["web_thickness_m"]) *
                     float(g["end_plate_thickness_ratio_to_web"]))
    stats = generate_mesh(
        folder / "shell.mail", refs["length_m"], g, {
            "axial_elements": p["mesh"]["axial_elements"][index - 1],
            "flange_width_elements": p["mesh"]["flange_width_elements"],
            "web_height_elements": p["mesh"]["web_height_elements"],
        }, end_plate_thickness_m=cap_thickness)

    # Only LA/LBA properties are written to the solver case file.
    case = {
        **refs,
        "E_MN_m2": p["material"]["E_MN_m2"],
        "nu": p["material"]["nu"],
        "flange_thickness_m": g["flange_thickness_m"],
        "web_thickness_m": g["web_thickness_m"],
        "end_plate_thickness_m": cap_thickness,
        "reference_force_MN": p["reference_force_MN"],
        "lba_num_modes": p["lba_num_modes"],
    }
    (folder / "case.json").write_text(
        json.dumps(case, indent=2) + "\n", encoding="utf-8")
    (folder / "mesh.json").write_text(
        json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    shutil.copy2(ROOT / (STEM + ".comm"), folder / (STEM + ".comm"))

    res = p["resources"]
    export = (
        f"P time_limit {res['time_limit_s']}\n"
        f"P memory_limit {res['memory_limit_MB']}\n"
        f"P ncpus {res['ncpus']}\n"
        f"P mpi_nbcpu {res['mpi_nbcpu']}\n"
        f"F comm {STEM}.comm D 1\n"
        f"F mess {STEM}.mess R 6\n"
        "F rmed Column_LA.med R 80\n"
        "F rmed Column_LBA.med R 81\n"
    )
    (folder / (STEM + ".export")).write_text(export, encoding="utf-8")
    print(f"PREPARED: M{index:02d} | {stats['num_elements']} QUAD9 | "
          f"{stats['num_nodes']} nodes | {folder}", flush=True)
    return folder


def execute(folder: Path, solver: str) -> None:
    """Run LA/LBA and verify that a buckling-mode table was created."""
    cmd = shutil.which(solver) or (solver if Path(solver).is_file() else None)
    if cmd is None:
        raise FileNotFoundError("Code_Aster launcher not found: " + solver)
    logfile = folder / (STEM + ".log")
    with logfile.open("w", encoding="utf-8") as stream:
        status = subprocess.run(
            [cmd, STEM + ".export"], cwd=folder, stdout=stream,
            stderr=subprocess.STDOUT, check=False).returncode
    if status:
        raise RuntimeError(f"Code_Aster returned {status}; inspect {logfile}")
    if not (folder / "Column_LBA_modes.csv").is_file():
        raise RuntimeError("Missing Column_LBA_modes.csv; check " + str(logfile))
    print("SOLVED:", folder, flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh-index", type=int, default=None)
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--aster", default="run_aster")
    args = parser.parse_args()
    p = read_parameters()
    counts = p["mesh"]["axial_elements"]
    if args.mesh_index is not None and not 1 <= args.mesh_index <= len(counts):
        parser.error(f"--mesh-index must be between 1 and {len(counts)}")
    if not args.prepare_only and not (
        shutil.which(args.aster) or Path(args.aster).is_file()
    ):
        parser.error("run_aster not found; use --prepare-only or activate Code_Aster")
    indices = (range(1, len(counts) + 1) if args.mesh_index is None
               else (args.mesh_index,))
    for index in indices:
        folder = prepare(p, index)
        if not args.prepare_only:
            execute(folder, args.aster)


if __name__ == "__main__":
    main()
