#!/usr/bin/env python3
"""Prepare or run the independent elastic torque test to evaluate J.

Examples:
  python3 run_torsion.py --mesh-index 2 --prepare-only
  python3 run_torsion.py --mesh-index 2

Only torsion_parameters.json and Column_TORSION.comm are used.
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
STEM = "Column_TORSION"


def read_parameters() -> dict:
    """Validate only the parameters needed for the torsion test."""
    p = json.loads(
        (ROOT / "torsion_parameters.json").read_text(encoding="utf-8"))
    if p["units"] != "MN-m-s":
        raise ValueError("This test requires MN-m-s")
    g, material = p["geometry"], p["material"]
    for key in ("width_m", "height_m", "flange_thickness_m",
                "web_thickness_m", "length_m"):
        if not 0. < float(g[key]) < math.inf:
            raise ValueError("Invalid geometry parameter: " + key)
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
    torque = float(p["torsion_test"]["torque_MNm"])
    if not 0. < torque < math.inf:
        raise ValueError("Torsional moment must be positive and finite")
    for key in ("ncpus", "mpi_nbcpu", "memory_limit_MB", "time_limit_s"):
        if type(p["resources"][key]) is not int or p["resources"][key] < 1:
            raise ValueError("Invalid resource: " + key)
    return p


def section_references(p: dict) -> dict:
    """Shear modulus and thin-wall Saint-Venant J for the three plates."""
    g = p["geometry"]
    b, h, tf, tw = (float(g[k]) for k in (
        "width_m", "height_m", "flange_thickness_m", "web_thickness_m"))
    e = float(p["material"]["E_MN_m2"])
    nu = float(p["material"]["nu"])
    return {
        "length_m": float(g["length_m"]),
        "G_MN_m2": e / (2. * (1. + nu)),
        "J_SV_thin_m4": (2. * b * tf**3 + (h - tf) * tw**3) / 3.,
    }


def prepare(p: dict, index: int) -> Path:
    """Build three longitudinal shell plates, without transverse end caps."""
    folder = ROOT / "results" / "torsion" / f"M{index:02d}"
    if folder.is_symlink():
        raise RuntimeError("Refusing to replace a result symlink")
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)

    g = p["geometry"]
    refs = section_references(p)
    stats = generate_mesh(
        folder / "shell.mail", refs["length_m"], g, {
            "axial_elements": p["mesh"]["axial_elements"][index - 1],
            "flange_width_elements": p["mesh"]["flange_width_elements"],
            "web_height_elements": p["mesh"]["web_height_elements"],
        }, end_plate_thickness_m=0.)

    # Sections A and B contain nodal coordinates for the torque fixture.
    # Their in-plane kinematic ties are implemented only by Column_TORSION.comm.
    case = {
        **refs,
        "E_MN_m2": p["material"]["E_MN_m2"],
        "nu": p["material"]["nu"],
        "flange_thickness_m": g["flange_thickness_m"],
        "web_thickness_m": g["web_thickness_m"],
        "torque_MNm": p["torsion_test"]["torque_MNm"],
        "sections": stats["sections"],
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
        "F rmed Column_TORSION.med R 80\n"
    )
    (folder / (STEM + ".export")).write_text(export, encoding="utf-8")
    print(f"PREPARED: M{index:02d} | {stats['num_elements']} QUAD9 | "
          f"{stats['num_nodes']} nodes | {folder}", flush=True)
    return folder


def execute(folder: Path, solver: str) -> None:
    """Run the torque test and verify that its J table was generated."""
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
    if not (folder / "Column_TORSION_J.csv").is_file():
        raise RuntimeError("Missing Column_TORSION_J.csv; check " + str(logfile))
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
