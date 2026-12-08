#!/usr/bin/env python3
"""Run the channel LA/LBA, imperfection, Riks and figures stages.

Edit parameters.json. Example: python3 run.py --stage riks --mesh-index 1
Each solver stage has independent inputs and results. Units: MN, m, s.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
from decimal import Decimal
from pathlib import Path
import shutil
import subprocess
import tempfile

from generate_mesh import generate_mesh
from pivot_tracking import add_pivot_columns


ROOT = Path(__file__).resolve().parent

# Each stage has its own mechanical model, solver script and output.
STAGES = {
    "lba": {
        "stem": "Column_LA_LBA",
        "med_files": ("Column_LA.med", "Column_LBA.med"),
        "expected_csv": "Column_LBA_modes.csv",
    },
    "imperfection": {
        "stem": "Column_Imperfection",
        "med_files": (),
        "expected_csv": "Column_Imperfection.json",
    },
    "riks": {
        "stem": "Column_Riks",
        "med_files": ("Column_Riks.med",),
        "expected_csv": "Column_Riks_trajectory.csv",
    },

}


def read_parameters(stage: str) -> dict:
    """Validate shared inputs, then only the selected stage's own inputs."""
    p = json.loads((ROOT / "parameters.json").read_text(encoding="utf-8"))
    if p["units"] != "MN-m-s":
        raise ValueError("This example requires MN-m-s")
    g, material = p["geometry"], p["material"]
    for key in ("flange_width_m", "web_half_height_m", "flange_thickness_m",
                "web_thickness_m", "length_m"):
        if not 0. < float(g[key]) < math.inf:
            raise ValueError("Invalid geometry parameter: " + key)
    if (float(g["flange_thickness_m"]) >= float(g["web_half_height_m"]) or
            float(g["web_thickness_m"]) >= float(g["flange_width_m"])):
        raise ValueError("Invalid channel plate dimensions")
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
                if not active_modes(p):
                    raise ValueError("A nonzero delta0/L is required for --stage imperfection")
            else:
                check_riks_parameters(p["riks"])
                check_material_parameters(p["riks"], material)
    else:
        raise ValueError("Unsupported analysis stage: " + stage)
    return p


def check_imperfection_parameters(p: dict) -> None:
    """Require unique positive mode indices and finite signed amplitudes."""
    modes = p["imperfection"]["modes"]
    if not isinstance(modes, list):
        raise ValueError("imperfection.modes must be a list")
    seen = set()
    for entry in modes:
        mode, alpha = entry["mode_positive"], entry["amplitude_over_L"]
        if type(mode) is not int or mode < 1 or mode in seen:
            raise ValueError("Mode indices must be unique positive integers")
        if type(alpha) not in (float, int) or not math.isfinite(alpha):
            raise ValueError("Each amplitude_over_L must be finite")
        seen.add(mode)
    # Validate the readable folder name before preparing any files.
    shape_id(active_modes(p), p["imperfection"].get("id"))


def active_modes(p: dict) -> list[dict]:
    """Ignore zero amplitudes and sort by index for a stable case identity."""
    return sorted(
        [dict(mode_positive=m["mode_positive"],
              amplitude_over_L=float(m["amplitude_over_L"]))
         for m in p["imperfection"]["modes"] if m["amplitude_over_L"] != 0],
        key=lambda m: m["mode_positive"])


def amplitude_code(alpha: float) -> str:
    """Encode a signed relative amplitude without rounding the stored value.

    0.0001 -> 0001; -0.00005 -> -00005; 1.25 -> 1p25.
    Values >= 1 retain a 'p' separator, even for integers (1 -> 1p0).
    """
    value = Decimal(str(alpha))
    if not value.is_finite() or value == 0:
        raise ValueError("A folder amplitude must be finite and nonzero")
    magnitude = abs(value)
    text = format(magnitude, "f")
    if "." in text:
        text = text.rstrip("0").rstrip(".")
    if magnitude < 1:
        code = text[2:]
    else:
        code = text.replace(".", "p") if "." in text else text + "p0"
    return ("-" if value < 0 else "") + code


def shape_id(modes: list[dict], identifier: str | None) -> str:
    """Use the explicit pattern ID and sorted active modal amplitudes."""
    if not modes:
        return "P00"
    if not isinstance(identifier, str) or re.fullmatch(r"I[0-9]{2,}", identifier) is None:
        raise ValueError("imperfection.id must be I followed by at least two digits")
    parts = [identifier]
    for entry in sorted(modes, key=lambda m: m["mode_positive"]):
        parts.extend((f"M{entry['mode_positive']}",
                      amplitude_code(entry["amplitude_over_L"])))
    name = "_".join(parts)
    # Reject excessive names rather than silently truncate or hash them.
    if len(name) > 240:
        raise ValueError("Imperfection folder name is too long")
    return name


def check_material_parameters(r: dict, material: dict) -> None:
    """Validate the selected law without restricting LA/LBA."""
    model = r.get("material_model")
    if model not in ("ELASTIC", "BILINEAR", "SMOOTH"):
        raise ValueError("riks.material_model must be ELASTIC, BILINEAR or SMOOTH")
    e = float(material["E_MN_m2"])
    if model == "BILINEAR":
        values = material["bilinear"]
        sy = values["yield_stress_MN_m2"]
        tangent = values["tangent_modulus_MN_m2"]
        if type(sy) not in (int, float) or not 0. < sy < math.inf:
            raise ValueError("bilinear.yield_stress_MN_m2 must be positive")
        if type(tangent) not in (int, float) or not 0. <= tangent < e:
            raise ValueError("bilinear.tangent_modulus_MN_m2 must be in [0,E)")
    elif model == "SMOOTH":
        values = material["smooth"]
        sy = values["proportional_limit_MN_m2"]
        proof = values["proof_stress_MN_m2"]
        offset = values["proof_plastic_strain"]
        n = values["exponent"]
        if any(type(v) not in (int, float) or not math.isfinite(v)
               for v in (sy, proof, offset, n)):
            raise ValueError("All smooth steel inputs must be finite numbers")
        if not (0. < sy < proof and offset > 0. and n > 0.):
            raise ValueError(
                "SMOOTH requires 0 < proportional_limit < proof_stress, "
                "positive proof plastic strain and exponent > 0")
        # Accept any positive real exponent, including n=1 and fractions.
        # Extreme combinations can overflow the calibrated coefficient.
        try:
            coeff = smooth_power_coefficient(material)
        except (OverflowError, ZeroDivisionError):
            raise ValueError("ECRO_PUIS coefficient is not representable") from None
        if not (math.isfinite(coeff) and coeff > 0.):
            raise ValueError("ECRO_PUIS coefficient must be finite and positive")


def smooth_power_coefficient(material: dict) -> float:
    """Calibrate ECRO_PUIS A_PUIS from the proportional limit and proof strain.

    For n=1 the uniaxial response is bilinear; the independent BILINEAR
    model remains available with its separately specified tangent modulus.
    In the native material model, SY is the proportional limit and
    coincides with the onset of plastic flow. For sigma >= SY:
      epsilon = sigma/E + a*SY/E*((sigma-SY)/SY)**n.
    At proof_stress, epsilon_plastic equals proof_plastic_strain.
    """
    curve = material["smooth"]
    sy = float(curve["proportional_limit_MN_m2"])
    proof = float(curve["proof_stress_MN_m2"])
    offset = float(curve["proof_plastic_strain"])
    n = float(curve["exponent"])
    return offset * float(material["E_MN_m2"]) / sy * (sy / (proof - sy))**n


def check_riks_parameters(r: dict) -> None:
    """Check the Riks continuation settings before launching Code_Aster."""
    if r.get("step_mode") not in ("AUTO", "FIXED"):
        raise ValueError("riks.step_mode must be AUTO or FIXED")
    # Through-thickness Simpson integration: COQUE_NCOU=1 preserves the previous setting.
    ncou = r.get("coque_ncou", 1)
    if type(ncou) is not int or ncou < 1:
        raise ValueError("riks.coque_ncou must be a positive integer")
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
    # One selector controls Newton, MUMPS, and negative-pivot diagnostics.
    if r.get("matrix_symmetry") not in ("SYM", "NONSYM"):
        raise ValueError("riks.matrix_symmetry must be SYM or NONSYM")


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
        case.update(section_area_m2=mesh_stats["section_area_m2"],
                    centroid_y_m=mesh_stats["centroid_y_m"])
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
                imperfection_modes=active_modes(p),
                imperfection_id=p["imperfection"]["id"] if active_modes(p) else "P00",
                shape_id=shape_id(active_modes(p), p["imperfection"].get("id")),
            )
            if p["riks"]["material_model"] == "BILINEAR":
                b = material["bilinear"]
                case.update(
                    yield_stress_MN_m2=float(b["yield_stress_MN_m2"]),
                    tangent_modulus_MN_m2=float(b["tangent_modulus_MN_m2"]),
                )
            elif p["riks"]["material_model"] == "SMOOTH":
                curve = material["smooth"]
                case.update(
                    smooth_proportional_limit_MN_m2=float(
                        curve["proportional_limit_MN_m2"]),
                    smooth_proof_stress_MN_m2=float(curve["proof_stress_MN_m2"]),
                    smooth_proof_plastic_strain=float(curve["proof_plastic_strain"]),
                    smooth_power_exponent=float(curve["exponent"]),
                    smooth_power_coefficient=smooth_power_coefficient(material),
                )
    return case


def checksum(path: Path) -> str:
    """Record exact source-mesh identity across LBA and imperfection runs."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def select_modal_source(p: dict, case: dict, folder: Path,
                        perfect_mesh: Path, index: int) -> None:
    """Map each positive mode index to its stored MED order."""
    source = ROOT / "results" / "lba" / f"M{index:02d}"
    med, table, lba_mesh = (source / name for name in
        ("Column_LBA.med", "Column_LBA_modes.csv", "shell.mail"))
    if not all(path.is_file() for path in (med, table, lba_mesh)):
        raise FileNotFoundError("Run LBA for this mesh first")
    if checksum(perfect_mesh) != checksum(lba_mesh):
        raise ValueError("LBA mesh and current perfect mesh differ; rerun LBA")
    with table.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    available = {int(row["positive_mode"]): row for row in rows}
    if len(available) != len(rows):
        raise ValueError("Duplicate positive-mode indices in LBA CSV")
    modes = active_modes(p)
    if any(m["mode_positive"] not in available for m in modes):
        raise ValueError("A selected positive mode is absent from the LBA CSV")
    case.update(
        imperfection_modes=modes,
        imperfection_id=p["imperfection"]["id"],
        shape_id=shape_id(modes, p["imperfection"]["id"]),
        modal_sources=[dict(m, lba_order=int(
            available[m["mode_positive"]]["NUME_ORDRE"])) for m in modes],
        lba_med=os.path.relpath(med, folder).replace("\\", "/"),
        lba_med_sha256=checksum(med),
        perfect_mesh_sha256=checksum(perfect_mesh),
    )


def apply_imperfect_mesh(p: dict, case: dict, folder: Path,
                        perfect_mesh: Path, index: int) -> None:
    """Reuse the verified geometry, independently of the material law."""
    source = ROOT / "results" / "imperfection" / shape_id(active_modes(p), p["imperfection"].get("id")) / f"M{index:02d}"
    imperfect = source / "Column_Imperfect.mail"
    metadata_path, case_path = source / "Column_Imperfection.json", source / "case.json"
    if not all(x.is_file() for x in (imperfect, metadata_path, case_path)):
        raise FileNotFoundError("Run the imperfection stage for this combination first")
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    src_case = json.loads(case_path.read_text(encoding="utf-8"))
    if src_case["imperfection_modes"] != active_modes(p):
        raise ValueError("Stored imperfection uses a different modal combination")
    if (src_case["imperfection_id"] != p["imperfection"]["id"] or
            src_case["shape_id"] != case["shape_id"]):
        raise ValueError("Stored imperfection uses a different identifier")
    if checksum(perfect_mesh) != src_case["perfect_mesh_sha256"]:
        raise ValueError("Stored imperfection belongs to another perfect mesh")
    if metadata["modal_sources"] != src_case["modal_sources"]:
        raise ValueError("Imperfection metadata and source modes differ")
    if metadata["lba_med_sha256"] != src_case["lba_med_sha256"]:
        raise ValueError("Inconsistent source MED fingerprint")
    if checksum(imperfect) != metadata["imperfect_mesh_sha256"]:
        raise ValueError("Stored imperfect mesh fingerprint differs")
    actual, expected = metadata["actual_max_m"], metadata["expected_max_m"]
    if not (math.isfinite(actual) and actual > 0 and
            math.isclose(actual, expected, rel_tol=1.e-6, abs_tol=1.e-8)):
        raise ValueError("Stored imperfection failed its amplitude check")
    shutil.copyfile(imperfect, perfect_mesh)
    case.update(
        imperfection=metadata,
        perfect_mesh_sha256=src_case["perfect_mesh_sha256"],
        input_mesh_sha256=checksum(perfect_mesh),
        lba_med_sha256=src_case["lba_med_sha256"],
    )


def prepare(p: dict, stage: str, index: int) -> Path:
    """Prepare in a sibling staging folder; preserve old results on failure.

    The temporary folder shares the final folder's parent, so relative
    LBA paths stored in case.json remain valid after promotion.
    """
    if stage == "riks":
        material = p["riks"]["material_model"].lower()
        shape = shape_id(active_modes(p), p["imperfection"].get("id"))
        folder = ROOT / "results" / "riks" / material / shape / f"M{index:02d}"
    elif stage == "imperfection":
        folder = ROOT / "results" / stage / shape_id(active_modes(p), p["imperfection"].get("id")) / f"M{index:02d}"
    else:
        folder = ROOT / "results" / stage / f"M{index:02d}"
    if folder.is_symlink():
        raise RuntimeError("Refusing to replace a result symlink")
    folder.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(
        prefix=f".{folder.name}.prepare-", dir=folder.parent))
    try:
        g = p["geometry"]
        config = STAGES[stage]
        size = float(p["mesh"]["element_sizes_m"][index - 1])
        stats = generate_mesh(staging / "shell.mail", g, size)
        end_plate_thickness = stats["end_plate_thickness_m"]
        case = prepare_case_data(p, stage, stats, end_plate_thickness)
        case["perfect_mesh_sha256"] = checksum(staging / "shell.mail")
        if stage == "imperfection":
            select_modal_source(p, case, staging, staging / "shell.mail", index)
        elif stage == "riks" and active_modes(p):
            apply_imperfect_mesh(p, case, staging, staging / "shell.mail", index)
        (staging / "case.json").write_text(
            json.dumps(case, indent=2) + "\n", encoding="utf-8")
        (staging / "mesh.json").write_text(
            json.dumps(stats, indent=2) + "\n", encoding="utf-8")

        stem = config["stem"]
        shutil.copy2(ROOT / (stem + ".comm"), staging / (stem + ".comm"))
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
        (staging / (stem + ".export")).write_text(export, encoding="utf-8")

    except Exception:
        # Missing/stale LBA and other preparation errors leave old results intact.
        shutil.rmtree(staging, ignore_errors=True)
        raise

    previous = None
    try:
        # Backup-and-promote only after every file was prepared successfully.
        if folder.exists():
            previous = Path(tempfile.mkdtemp(
                prefix=f".{folder.name}.previous-", dir=folder.parent))
            previous.rmdir()
            folder.rename(previous)
        staging.rename(folder)
    except Exception:
        if previous is not None and previous.exists() and not folder.exists():
            previous.rename(folder)
        shutil.rmtree(staging, ignore_errors=True)
        raise
    if previous is not None:
        try:
            shutil.rmtree(previous)
        except OSError as exc:
            print(f"WARNING: old result backup retained at {previous}: {exc}",
                  flush=True)
    print(
        f"PREPARED: {stage} M{index:02d} | target={size:.6g} m "
        f"| nx={stats['nx']}, ny={stats['ny']}, nz={stats['nz']} "
        f"| {stats['num_quad9']} QUAD9 "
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
    if stage == "lba":
        if not (folder / "Column_LA_stress.csv").is_file():
            raise RuntimeError("Missing LA stress check")
    elif stage == "imperfection":
        if not (folder / "Column_Imperfect.mail").is_file():
            raise RuntimeError("The normalized imperfect mesh was not exported")
        metadata_path = folder / "Column_Imperfection.json"
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        metadata["imperfect_mesh_sha256"] = checksum(folder / "Column_Imperfect.mail")
        metadata_path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    elif stage == "riks":
        case = json.loads((folder / "case.json").read_text(encoding="utf-8"))
        if case["riks"]["matrix_symmetry"] == "SYM":
            # Only symmetric factorization provides a meaningful negative-pivot count.
            # In NONSYM, the CSV contains equilibrium-path variables only.
            add_pivot_columns(folder, stem)
    print("SOLVED:", folder, flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=(*STAGES, "figures"), default="lba")
    parser.add_argument("--mesh-index", type=int, default=None)
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--aster", default="run_aster")
    args = parser.parse_args()
    # Plotting stage: does not prepare solver folders or require run_aster.
    if args.stage == "figures":
        if args.prepare_only:
            parser.error("--prepare-only is not available for --stage figures")
        from plot_results import draw_selected
        config = json.loads((ROOT / "parameters.json").read_text(encoding="utf-8"))
        sizes = config["mesh"]["element_sizes_m"]
        if args.mesh_index is not None and not 1 <= args.mesh_index <= len(sizes):
            parser.error(f"--mesh-index must be between 1 and {len(sizes)}")
        indices = (range(1, len(sizes) + 1) if args.mesh_index is None
                   else (args.mesh_index,))
        draw_selected(indices, explicit=args.mesh_index is not None)
        return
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
