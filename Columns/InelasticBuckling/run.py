#!/usr/bin/env python3
"""Run one selected analysis with a common geometry and parameter file.

Examples:
  python3 run.py --stage lba --mesh-index 3
  python3 run.py --stage riks --mesh-index 3
  python3 run.py --stage torsion --mesh-index 3
  python3 run.py --stage imperfection --mesh-index 3 --prepare-only

LA/LBA, modal imperfections, Riks and torsion retain independent .comm files.
Riks supports both elastic and elastoplastic constitutive laws.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

from generate_mesh import generate_mesh
from pivot_tracking import add_pivot_columns


ROOT = Path(__file__).resolve().parent

# Each stage has its own mechanical model, solver script and output.
STAGES = {
    "lba": {
        "stem": "Column_LA_LBA",
        "med_files": ("Column_LA.med", "Column_LBA.med"),
        "expected_csv": "Column_LBA_modes.csv",
        "end_plates": True,
    },
    "imperfection": {
        "stem": "Column_Imperfection",
        "med_files": (),
        "expected_csv": "Column_Imperfection.json",
        "end_plates": True,
    },
    "riks": {
        "stem": "Column_Riks",
        "med_files": ("Column_Riks.med",),
        "expected_csv": "Column_Riks_trajectory.csv",
        "end_plates": True,
    },
    "torsion": {
        "stem": "Column_TORSION",
        "med_files": ("Column_TORSION.med",),
        "expected_csv": "Column_TORSION_J.csv",
        "end_plates": False,
    },
}


def read_parameters(stage: str) -> dict:
    """Validate shared inputs, then only the selected stage's own inputs."""
    p = json.loads((ROOT / "parameters.json").read_text(encoding="utf-8"))
    if p["units"] != "MN-m-s":
        raise ValueError("This example requires MN-m-s")
    g, material = p["geometry"], p["material"]
    for key in ("width_m", "height_m", "flange_thickness_m",
                "web_thickness_m", "length_m"):
        if not 0. < float(g[key]) < math.inf:
            raise ValueError("Invalid geometry parameter: " + key)
    if (2. * float(g["flange_thickness_m"]) >= float(g["height_m"]) or
            float(g["web_thickness_m"]) >= float(g["width_m"])):
        raise ValueError("Invalid I-section plate dimensions")
    if not (0. < float(material["E_MN_m2"]) < math.inf and
            -1. < float(material["nu"]) < 0.5):
        raise ValueError("Invalid elastic material")
    sizes = p["mesh"]["element_sizes_m"]
    if not isinstance(sizes, list) or not sizes or any(
        not isinstance(size, (int, float)) or isinstance(size, bool) or
        not 0. < size < math.inf for size in sizes
    ):
        raise ValueError("mesh.element_sizes_m must be a nonempty list of positive sizes in m")
    for key in ("ncpus", "mpi_nbcpu", "memory_limit_MB", "time_limit_s"):
        if type(p["resources"][key]) is not int or p["resources"][key] < 1:
            raise ValueError("Invalid resource: " + key)

    if stage in ("lba", "imperfection", "riks"):
        ratio = float(g["end_plate_thickness_ratio_to_web"])
        if not 0. < ratio < math.inf:
            raise ValueError("End-plate thickness ratio must be positive")
        if not 0. < float(p["reference_force_MN"]) < math.inf:
            raise ValueError("Reference compression force must be positive")
        if stage == "lba":
            if type(p["lba_num_modes"]) is not int or p["lba_num_modes"] < 1:
                raise ValueError("lba_num_modes must be a positive integer")
        else:
            check_imperfection_parameters(p)
            if stage == "imperfection":
                if p["imperfection"]["amplitude_over_L"] == 0.:
                    raise ValueError("A nonzero delta0/L is required for --stage imperfection")
            else:
                check_riks_parameters(p["riks"])
                check_material_parameters(p["riks"], material)
    elif stage == "torsion":
        if not 0. < float(p["torsion_test"]["torque_MNm"]) < math.inf:
            raise ValueError("Torsional moment must be positive")
    else:
        raise ValueError("Unsupported analysis stage: " + stage)
    return p


def check_imperfection_parameters(p: dict) -> None:
    """Validate a signed modal amplitude and selected positive LBA index."""
    imp = p["imperfection"]
    mode, alpha = imp["mode_positive"], imp["amplitude_over_L"]
    if type(p["lba_num_modes"]) is not int or p["lba_num_modes"] < 1:
        raise ValueError("lba_num_modes must be a positive integer")
    if type(mode) is not int or not 1 <= mode <= p["lba_num_modes"]:
        raise ValueError("imperfection.mode_positive must select a requested positive mode")
    if type(alpha) not in (int, float) or not math.isfinite(alpha):
        raise ValueError("imperfection.amplitude_over_L must be a finite signed number")


def check_material_parameters(r: dict, material: dict) -> None:
    """Validate only the selected nonlinear constitutive law."""
    model = r.get("material_model")
    if model not in ("ELASTIC", "ELASTOPLASTIC"):
        raise ValueError("riks.material_model must be ELASTIC or ELASTOPLASTIC")
    if model == "ELASTOPLASTIC":
        sy, hardening = material["yield_stress_MN_m2"], material["hardening_tangent_MN_m2"]
        e = float(material["E_MN_m2"])
        if type(sy) not in (int, float) or not 0. < sy < math.inf:
            raise ValueError("Yield stress must be finite and positive")
        if type(hardening) not in (int, float) or not 0. <= hardening < e:
            raise ValueError("Hardening tangent must be finite and within [0,E)")


def check_riks_parameters(r: dict) -> None:
    """Check the Riks continuation settings before launching Code_Aster."""
    if r.get("step_mode") not in ("AUTO", "FIXED"):
        raise ValueError("riks.step_mode must be AUTO or FIXED")
    positive = (
        "total_arc_length_m", "initial_arc_step_m", "fixed_arc_step_m",
        "min_arc_step_m", "max_arc_step_m", "arc_scale_factor",
        "relative_residual_tolerance",
    )
    for name in positive:
        value = r[name]
        if (type(value) not in (int, float) or
                not 0. < value < math.inf):
            raise ValueError("riks." + name + " must be positive and finite")
    total = r["total_arc_length_m"]
    if not (r["min_arc_step_m"] <= r["initial_arc_step_m"] <=
            r["max_arc_step_m"] < total):
        raise ValueError("Require min <= initial <= max < total Riks step")
    if not r["fixed_arc_step_m"] < total:
        raise ValueError("riks.fixed_arc_step_m must be less than total")
    for name in (
        "max_steps", "fast_newton_iterations", "max_newton_iterations",
        "failure_subdivision_count", "failure_subdivision_levels",
    ):
        if type(r[name]) is not int or r[name] < 1:
            raise ValueError("riks." + name + " must be a positive integer")
    if math.ceil(total / r["fixed_arc_step_m"]) > r["max_steps"]:
        raise ValueError("Nominal FIXED step count exceeds riks.max_steps")
    value = r["step_increase_percent"]
    if type(value) not in (int, float) or not 0. <= value < math.inf:
        raise ValueError("riks.step_increase_percent must be nonnegative")
    if type(r["pivot_diagnostics"]) is not bool:
        raise ValueError("riks.pivot_diagnostics must be boolean")


def euler_references(p: dict) -> dict:
    """Euler benchmarks refer only to the three longitudinal plates."""
    g = p["geometry"]
    b, h, tf, tw = (float(g[key]) for key in (
        "width_m", "height_m", "flange_thickness_m", "web_thickness_m"))
    length = float(g["length_m"])
    hw = h - tf
    zf = hw / 2.
    area = 2. * b * tf + tw * hw
    iy = 2. * (b * tf * zf**2 + b * tf**3 / 12.) + tw * hw**3 / 12.
    iz = 2. * tf * b**3 / 12. + hw * tw**3 / 12.
    e = float(p["material"]["E_MN_m2"])
    return {
        "length_m": length,
        "shell_area_m2": area,
        "shell_Iy_m4": iy,
        "shell_Iz_m4": iz,
        "Euler_weak_MN": math.pi**2 * e * min(iy, iz) / length**2,
        "Euler_strong_MN": math.pi**2 * e * max(iy, iz) / length**2,
    }


def prepare_case_data(p: dict, stage: str, mesh_stats: dict,
                      end_plate_thickness: float) -> dict:
    """Keep each solver input independent despite the shared parameter file."""
    g, material = p["geometry"], p["material"]
    case = {
        "length_m": float(g["length_m"]),
        "E_MN_m2": float(material["E_MN_m2"]),
        "nu": float(material["nu"]),
        "flange_thickness_m": float(g["flange_thickness_m"]),
        "web_thickness_m": float(g["web_thickness_m"]),
    }
    if stage in ("lba", "imperfection", "riks"):
        case.update(euler_references(p))
        case.update(
            end_plate_thickness_m=end_plate_thickness,
            reference_force_MN=float(p["reference_force_MN"]),
        )
        if stage == "lba":
            case["lba_num_modes"] = p["lba_num_modes"]
        elif stage == "riks":
            case.update(
                riks=p["riks"],
                material_model=p["riks"]["material_model"],
                mode_positive=p["imperfection"]["mode_positive"],
                amplitude_over_L=float(p["imperfection"]["amplitude_over_L"]),
            )
            if p["riks"]["material_model"] == "ELASTOPLASTIC":
                case.update(
                    yield_stress_MN_m2=float(material["yield_stress_MN_m2"]),
                    hardening_tangent_MN_m2=float(material["hardening_tangent_MN_m2"]),
                )
    elif stage == "torsion":
        b, h, tf, tw = (float(g[key]) for key in (
            "width_m", "height_m", "flange_thickness_m", "web_thickness_m"))
        e, nu = float(material["E_MN_m2"]), float(material["nu"])
        case.update(
            torque_MNm=float(p["torsion_test"]["torque_MNm"]),
            G_MN_m2=e / (2. * (1. + nu)),
            J_SV_thin_m4=(2. * b * tf**3 + (h - tf) * tw**3) / 3.,
            sections=mesh_stats["sections"],
        )
    return case


def prepare(p: dict, stage: str, index: int) -> Path:
    """Build the target-size mesh and inputs for one selected analysis."""
    folder = ROOT / "results" / stage / f"M{index:02d}"
    if folder.is_symlink():
        raise RuntimeError("Refusing to replace a result symlink")
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)

    g = p["geometry"]
    config = STAGES[stage]
    size = float(p["mesh"]["element_sizes_m"][index - 1])
    end_plate_thickness = (
        float(g["web_thickness_m"]) *
        float(g["end_plate_thickness_ratio_to_web"])
        if config["end_plates"] else 0.
    )

    stats = generate_mesh(
        folder / "shell.mail", float(g["length_m"]), g,
        {"element_size_m": size},
        end_plate_thickness_m=end_plate_thickness,
    )
    case = prepare_case_data(p, stage, stats, end_plate_thickness)
    (folder / "case.json").write_text(
        json.dumps(case, indent=2) + "\n", encoding="utf-8")
    (folder / "mesh.json").write_text(
        json.dumps(stats, indent=2) + "\n", encoding="utf-8")

    stem = config["stem"]
    shutil.copy2(ROOT / (stem + ".comm"), folder / (stem + ".comm"))
    res = p["resources"]
    med_files = "".join(
        f"F rmed {name} R {80 + i}\n"
        for i, name in enumerate(config["med_files"])
    )
    export = (
        f"P time_limit {res['time_limit_s']}\n"
        f"P memory_limit {res['memory_limit_MB']}\n"
        f"P ncpus {res['ncpus']}\n"
        f"P mpi_nbcpu {res['mpi_nbcpu']}\n"
        f"F comm {stem}.comm D 1\n"
        f"F mess {stem}.mess R 6\n"
        f"{med_files}"
    )
    (folder / (stem + ".export")).write_text(export, encoding="utf-8")
    print(
        f"PREPARED: {stage} M{index:02d} | target={size:.6g} m "
        f"| nx={stats['axial_elements']}, "
        f"ny={stats['flange_width_elements']}, "
        f"nz={stats['web_height_elements']} "
        f"| {stats['num_elements']} QUAD9 "
        f"| {stats['num_nodes']} nodes | {folder}", flush=True,
    )
    return folder


def execute(folder: Path, stage: str, solver: str) -> None:
    """Run the selected solver script and check its required CSV output."""
    cmd = shutil.which(solver) or (solver if Path(solver).is_file() else None)
    if cmd is None:
        raise FileNotFoundError("Code_Aster launcher not found: " + solver)
    config = STAGES[stage]
    stem = config["stem"]
    logfile = folder / (stem + ".log")
    with logfile.open("w", encoding="utf-8") as stream:
        status = subprocess.run(
            [cmd, stem + ".export"], cwd=folder,
            stdout=stream, stderr=subprocess.STDOUT, check=False,
        ).returncode
    if status:
        raise RuntimeError(f"Code_Aster returned {status}; inspect {logfile}")
    if not (folder / config["expected_csv"]).is_file():
        raise RuntimeError(
            "Missing " + config["expected_csv"] + "; check " + str(logfile))
    if stage == "gna":
        case = json.loads((folder / "case.json").read_text(encoding="utf-8"))
        if case["riks"]["pivot_diagnostics"]:
            # Verification C03 workflow: interpret only converged steps,
            # using the actual MUMPS/Lagrange counts from the .mess file.
            add_pivot_columns(folder, stem)
    print("SOLVED:", folder, flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=tuple(STAGES), default="lba")
    parser.add_argument("--mesh-index", type=int, default=None)
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--aster", default="run_aster")
    args = parser.parse_args()
    p = read_parameters(args.stage)
    sizes = p["mesh"]["element_sizes_m"]
    if args.mesh_index is not None and not 1 <= args.mesh_index <= len(sizes):
        parser.error(f"--mesh-index must be between 1 and {len(sizes)}")
    if not args.prepare_only and not (
        shutil.which(args.aster) or Path(args.aster).is_file()
    ):
        parser.error("run_aster not found; activate Code_Aster or use --prepare-only")
    indices = range(1, len(sizes) + 1) if args.mesh_index is None else (
        args.mesh_index,
    )
    for index in indices:
        folder = prepare(p, args.stage, index)
        if not args.prepare_only:
            execute(folder, args.stage, args.aster)


if __name__ == "__main__":
    main()
