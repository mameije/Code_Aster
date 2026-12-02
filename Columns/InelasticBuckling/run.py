#!/usr/bin/env python3
"""Analytical preflight for the HEB 200 InelasticBuckling example.

The elastic LA/LBA stage is prepared but has not been solver-verified. It evaluates analytical Euler / rounded-steel references and prepares/runs
native elastic LA/LBA. Inelastic FE is not implemented yet.

Usage:
    python3 run.py --stage preflight --material all
    python3 run.py --stage preflight --material rounded_steel
    python3 run.py --stage figures --material all
    python3 run.py --stage lba --material elastic --mesh-index 1 --prepare-only
    python3 run.py --stage lba --material elastic
    python3 run.py --stage all --material all

The --stage and --material options follow the conventions of CodeAster-Verification.
The `all` stage now includes elastic LA/LBA and therefore requires Code_Aster.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def positive(value: object, name: str) -> float:
    """Reject invalid numbers, NaNs, infinities and booleans."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a positive real number")
    result = float(value)
    if not math.isfinite(result) or result <= 0.0:
        raise ValueError(f"{name} must be finite and positive")
    return result


def load_parameters() -> dict:
    """Read all physical inputs from a single versioned JSON file."""
    data = json.loads((ROOT / "parameters.json").read_text(encoding="utf-8"))
    if data.get("units") != "MN-m-s":
        raise ValueError("Only the MN-m-s unit system is supported")
    s, g, m = data["section"], data["geometry"], data["material"]
    for key in ("area_m2", "Iy_m4", "Iz_m4", "Jx_m4"):
        positive(s[key], f"section.{key}")
    if s["buckling_axis"] not in ("weak", "strong"):
        raise ValueError("section.buckling_axis must be weak or strong")
    if g["end_conditions"] != "pinned-pinned":
        raise ValueError("The current analytical solution assumes pinned-pinned ends")
    for key in ("effective_slenderness", "effective_length_factor"):
        positive(g[key], f"geometry.{key}")
    if g["effective_length_factor"] != 1.0:
        raise ValueError("Only K=1 is implemented for this initial beam test")
    positive(m["E_MN_m2"], "material.E_MN_m2")
    positive(m["reference_stress_MN_m2"], "material.reference_stress_MN_m2")
    if isinstance(m["nu"], bool) or not isinstance(m["nu"], (int, float)) or not -1.0 < m["nu"] < 0.5:
        raise ValueError("material.nu must lie strictly between -1 and 0.5")
    if m["selected"] not in m["models"]:
        raise ValueError("Unknown selected material model")
    if m["models"].get("elastic", {}).get("type") != "elastic":
        raise ValueError("Missing elastic reference model")
    r = m["models"].get("rounded_steel", {})
    if r.get("type") != "ramberg_osgood":
        raise ValueError("Missing rounded steel model")
    for key in ("offset_plastic_strain", "exponent", "first_traction_stress_ratio",
                "last_traction_stress_ratio"):
        positive(r[key], f"rounded_steel.{key}")
    if r["exponent"] <= 1.0:
        raise ValueError("Ramberg-Osgood exponent must exceed 1")
    if not (0.0 < r["first_traction_stress_ratio"] < 1.0
            < r["last_traction_stress_ratio"]):
        raise ValueError("The traction tabulation must straddle the reference stress")
    if type(r["traction_points"]) is not int or r["traction_points"] < 20:
        raise ValueError("traction_points must be an integer of at least 20")
    sizes = data.get("mesh_sizes_m")
    if not isinstance(sizes, list) or not sizes or len(sizes) != len(set(sizes)):
        raise ValueError("mesh_sizes_m must be nonempty and distinct")
    for size in sizes:
        positive(size, "mesh_sizes_m item")
    if type(data.get("lba_num_modes")) is not int or not 1 <= data["lba_num_modes"] <= 128:
        raise ValueError("lba_num_modes must be an integer from 1 to 128")
    positive(data.get("lba_search_upper_euler_factor"), "lba_search_upper_euler_factor")
    if data["lba_search_upper_euler_factor"] <= 1.0:
        raise ValueError("lba_search_upper_euler_factor must be greater than one")
    if type(data.get("lba_max_modes_in_band")) is not int or not (
        data["lba_num_modes"] <= data["lba_max_modes_in_band"] <= 512
    ):
        raise ValueError("lba_max_modes_in_band must cover requested modes")
    positive(data.get("reference_force_MN"), "reference_force_MN")
    resources = data.get("lba_resources", {})
    for key in ("ncpus", "mpi_nbcpu", "memory_limit_MB", "time_limit_s"):
        if type(resources.get(key)) is not int or resources[key] < 1:
            raise ValueError(f"lba_resources.{key} must be a positive integer")
    return data


def geometry(data: dict) -> dict:
    """Set column length from the chosen principal-axis slenderness."""
    s, g = data["section"], data["geometry"]
    I = min(s["Iy_m4"], s["Iz_m4"]) if s["buckling_axis"] == "weak" else max(s["Iy_m4"], s["Iz_m4"])
    r = math.sqrt(I / s["area_m2"])
    Le = g["effective_slenderness"] * r
    L = Le / g["effective_length_factor"]
    return {"I_buckling_m4": I, "radius_of_gyration_m": r,
            "effective_length_m": Le, "physical_length_m": L,
            "slenderness": Le / r,
            "other_axis_slenderness": L / math.sqrt((max(s["Iy_m4"],s["Iz_m4"]) if s["buckling_axis"] == "weak" else min(s["Iy_m4"],s["Iz_m4"])) / s["area_m2"])}


def steel_strain(sigma: float, E: float, sy: float, offset: float, n: float) -> float:
    """Monotone Ramberg-Osgood total strain; sigma is stress magnitude."""
    return sigma / E + offset * (sigma / sy) ** n


def steel_tangent(sigma: float, E: float, sy: float, offset: float, n: float) -> float:
    """Analytical loading tangent of the monotone stress-strain curve."""
    return 1.0 / (1.0/E + offset * n / sy * (sigma/sy)**(n-1.0))


def tangent_bifurcation(E: float, sy: float, offset: float, n: float, slenderness: float) -> dict:
    """Solve sigma=pi^2*Et(sigma)/lambda^2 by bisection.

    Assumes uniform axial stress, smooth monotone tangent modulus,
    symmetric pinned-pinned beam and an admissible all-loading branch.
    This is a theoretical tangent-modulus reference, not a numerical FE run.
    """
    def residual(sigma: float) -> float:
        return math.pi**2 * steel_tangent(sigma,E,sy,offset,n)/slenderness**2 - sigma

    lo = 0.0
    hi = max(sy,math.pi**2*E/slenderness**2)
    while residual(hi) > 0.0:
        hi *= 2.0
    for _ in range(150):
        mid = 0.5*(lo+hi)
        if residual(mid)>0.0:
            lo=mid
        else:
            hi=mid
    sigma=0.5*(lo+hi)
    return {"tangent_bifurcation_stress_MN_m2":sigma,
            "tangent_modulus_at_bifurcation_MN_m2":steel_tangent(sigma,E,sy,offset,n),
            "total_strain_at_bifurcation":steel_strain(sigma,E,sy,offset,n)}


def write_csv(path: Path, columns: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer=csv.DictWriter(handle,fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def run_preflight(data: dict, selected: str) -> None:
    s, m = data["section"], data["material"]
    g = geometry(data)
    A, E, sy = s["area_m2"], m["E_MN_m2"], m["reference_stress_MN_m2"]
    lam = g["slenderness"]
    sigma_euler = math.pi**2 * E / lam**2
    payload = {"case_id": data["case_id"], "units": data["units"],
               "material": selected, "geometry": g,
               "Euler_stress_MN_m2":sigma_euler,
               "Euler_load_MN":A*sigma_euler,
               "reference_stress_MN_m2":sy,
               "reference_stress_load_MN":A*sy,
               "reference_stress_is_offset_criterion":selected=="rounded_steel",
               "status":"Analytical preflight only; no Code_Aster solve"}
    results = ROOT/"results"
    results.mkdir(exist_ok=True)
    if selected=="elastic":
        payload["tangent_bifurcation_stress_MN_m2"]=sigma_euler
        payload["tangent_bifurcation_load_MN"]=A*sigma_euler
    elif selected=="rounded_steel":
        r = m["models"][selected]
        n, offset = r["exponent"], r["offset_plastic_strain"]
        payload.update(tangent_bifurcation(E,sy,offset,n,lam))
        payload["tangent_bifurcation_load_MN"]=A*payload["tangent_bifurcation_stress_MN_m2"]
        # The first Aster TRACTION point defines the initial elastic limit.
        # Here it is set at 0.2*reference stress: the missing plastic strain
        # below it is intentionally negligible but NOT exactly zero.
        first=sy*r["first_traction_stress_ratio"]
        last=sy*r["last_traction_stress_ratio"]
        p_first=offset*(first/sy)**n
        rows=[]
        for i in range(r["traction_points"]):
            sigma=first+(last-first)*i/(r["traction_points"]-1)
            strain=steel_strain(sigma,E,sy,offset,n)-p_first
            rows.append({"total_strain":strain,"stress_MN_m2":sigma,
                         "Et_analytic_MN_m2":steel_tangent(sigma,E,sy,offset,n),
                         "plastic_strain_tabulated":strain-sigma/E})
        write_csv(results/"rounded_steel_traction.csv",list(rows[0]),rows)
        payload["traction_curve"]={"first_stress_MN_m2":first,
            "last_stress_MN_m2":last,"points":len(rows),
            "first_point_plastic_strain":0.0,
            "omitted_Ramberg_Osgood_plastic_strain_below_first_point":p_first,
            "note":"Piecewise-linear candidate for VMIS_ISOT_TRAC; not solver-tested."}
    else:
        raise ValueError("Unknown material model: "+selected)
    (results/f"{selected}_reference.json").write_text(
        json.dumps(payload,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(f"{selected}: L/r={lam:.3f}; L={g['physical_length_m']:.6f} m; "
          f"P_E={payload['Euler_load_MN']:.6f} MN; "
          f"P_ref={payload['reference_stress_load_MN']:.6f} MN; "
          f"P_t,analytical={payload['tangent_bifurcation_load_MN']:.6f} MN")



def prepare_lba(data: dict, index: int) -> tuple[Path, str]:
    """Prepare an isolated elastic LA/LBA job without running the solver."""
    import hashlib
    import shutil
    from generate_mesh import generate_mesh

    folder = ROOT / "results" / "lba" / f"M{index:02d}"
    # Only the explicitly selected mesh folder is replaced.
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    g = geometry(data)
    size = data["mesh_sizes_m"][index-1]
    mesh = generate_mesh(folder/"column.mail", g["physical_length_m"], size)
    (folder/"mesh.json").write_text(json.dumps(mesh, indent=2)+"\n", encoding="utf-8")
    section, material = data["section"], data["material"]
    digest = hashlib.sha256(json.dumps(data, sort_keys=True).encode("utf-8")).hexdigest()
    case = {
        "case_id": data["case_id"], "units": data["units"], "material": "elastic",
        "mesh_index": index, "parameters_sha256": digest,
        "A_m2": section["area_m2"], "Iy_m4": section["Iy_m4"],
        "Iz_m4": section["Iz_m4"], "Jx_m4": section["Jx_m4"],
        "E_MN_m2": material["E_MN_m2"], "nu": material["nu"],
        "reference_force_MN": data["reference_force_MN"],
        "P_Euler_MN": math.pi**2 * material["E_MN_m2"] * g["I_buckling_m4"]
                      / g["effective_length_m"]**2,
        "lba_num_modes": data["lba_num_modes"],
        "lba_search_upper_euler_factor": data["lba_search_upper_euler_factor"],
        "lba_max_modes_in_band": data["lba_max_modes_in_band"],
        "length_m": g["physical_length_m"],
    }
    (folder/"case.json").write_text(json.dumps(case, indent=2)+"\n", encoding="utf-8")
    command = "Column_LA_LBA"
    shutil.copy2(ROOT/(command+".comm"), folder/(command+".comm"))
    resources = data["lba_resources"]
    export = (
        f"P time_limit {resources['time_limit_s']}\n"
        f"P memory_limit {resources['memory_limit_MB']}\n"
        f"P ncpus {resources['ncpus']}\n"
        f"P mpi_nbcpu {resources['mpi_nbcpu']}\n"
        f"F comm {command}.comm D 1\n"
        f"F mess {command}.mess R 6\n"
        "F rmed Column_LA.med R 80\n"
        "F rmed Column_LBA.med R 81\n"
    )
    (folder/(command+".export")).write_text(export, encoding="utf-8")
    print(f"PREPARED: {folder} | {mesh['num_elements']} SEG2 elements", flush=True)
    return folder, command


def execute_lba(folder: Path, command: str, solver: str) -> None:
    """Execute native Code_Aster and require a resulting mode table."""
    import shutil
    import subprocess
    program = shutil.which(solver) or (solver if Path(solver).is_file() else None)
    if program is None:
        raise FileNotFoundError(f"Cannot find Code_Aster launcher: {solver}")
    logfile = folder/(command+".log")
    with logfile.open("w", encoding="utf-8") as stream:
        status = subprocess.run([program, command+".export"], cwd=folder,
            stdout=stream, stderr=subprocess.STDOUT, check=False).returncode
    if status:
        raise RuntimeError(f"run_aster exited with {status}; inspect {logfile}")
    output = folder/"Column_LBA_modes.csv"
    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError(f"Missing buckling modes after solver run: {output}")
    print(f"LBA SUCCESS: {output}", flush=True)


def summarize_lba(data: dict) -> None:
    """Build a table from completed meshes with matching physical parameters."""
    import hashlib
    digest = hashlib.sha256(json.dumps(data, sort_keys=True).encode("utf-8")).hexdigest()
    rows = []
    for index in range(1, len(data["mesh_sizes_m"])+1):
        folder = ROOT/"results"/"lba"/f"M{index:02d}"
        paths = (folder/"case.json", folder/"mesh.json", folder/"Column_LBA_modes.csv")
        if any(not item.is_file() for item in paths):
            continue
        case = json.loads(paths[0].read_text(encoding="utf-8"))
        if case.get("parameters_sha256") != digest:
            print(f"SKIPPED: old configuration in {folder}")
            continue
        mesh = json.loads(paths[1].read_text(encoding="utf-8"))
        with paths[2].open(newline="", encoding="utf-8") as stream:
            modes = list(csv.DictReader(stream))
        if not modes:
            continue
        # A torsional mode can precede the Euler bending mode.
        # Preserve the true first global eigenvalue, but use the
        # Euler-nearest candidate for the specific flexural comparison.
        if "Euler_candidate" not in modes[0]:
            raise RuntimeError(
                f"Old LBA CSV format in {folder}; rerun with the updated .comm"
            )
        candidates = [row for row in modes if row["Euler_candidate"] == "yes"]
        if len(candidates) != 1:
            raise ValueError(f"Expected one Euler candidate in {folder}")
        first_global = float(modes[0]["critical_load_MN"])
        euler_nearest = float(candidates[0]["critical_load_MN"])
        reference = float(case["P_Euler_MN"])
        rows.append({
            "mesh": f"M{index:02d}", "nominal_size_m": mesh["nominal_size_m"],
            "actual_size_m": mesh["actual_size_m"],
            "elements": mesh["num_elements"],
            "num_positive_modes": len(modes),
            "first_global_critical_load_MN": first_global,
            "Euler_candidate_positive_mode": candidates[0]["positive_mode"],
            "Euler_candidate_load_MN": euler_nearest,
            "Euler_load_MN": reference,
            "Euler_candidate_error_pct": 100*(euler_nearest-reference)/reference,
            "candidate_change_from_previous_pct": "",
        })
    for i in range(1, len(rows)):
        previous = rows[i-1]["Euler_candidate_load_MN"]
        current = rows[i]["Euler_candidate_load_MN"]
        rows[i]["candidate_change_from_previous_pct"] = 100*(current-previous)/current
    if rows:
        target = ROOT/"results"/"lba"/"convergence.csv"
        target.parent.mkdir(parents=True, exist_ok=True)
        write_csv(target, list(rows[0]), rows)
        print(f"CONVERGENCE: {len(rows)} numerical meshes | {target}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("preflight", "lba", "figures", "all"),
        default="all", help="Analytical preflight, elastic LA/LBA, plots, or full workflow")
    parser.add_argument("--material", choices=("elastic", "rounded_steel", "all"),
        default="all", help="Inelastic FE analysis is not yet implemented")
    parser.add_argument("--mesh-index", type=int, default=None,
        help="One 1-based mesh index; omitted selects all configured meshes")
    parser.add_argument("--prepare-only", action="store_true",
        help="Prepare LBA inputs without running Code_Aster")
    parser.add_argument("--aster", default="run_aster",
        help="Native Code_Aster launcher (default: run_aster)")
    args = parser.parse_args()
    data = load_parameters()
    sizes = data["mesh_sizes_m"]
    if args.mesh_index is not None and not 1 <= args.mesh_index <= len(sizes):
        parser.error(f"mesh-index must be between 1 and {len(sizes)}")
    if args.prepare_only and args.stage != "lba":
        parser.error("--prepare-only is available only with --stage lba")
    if args.stage == "preflight" and args.mesh_index is not None:
        parser.error("--mesh-index does not apply to preflight")
    if args.stage in ("lba", "all") and args.material == "rounded_steel":
        parser.error("Inelastic FE is not implemented; use --stage preflight for rounded_steel")
    materials = ("elastic", "rounded_steel") if args.material == "all" else (args.material,)
    if args.stage in ("preflight", "all"):
        for material in materials:
            run_preflight(data, material)
    if args.stage in ("lba", "all"):
        import shutil
        if not args.prepare_only and not (shutil.which(args.aster) or Path(args.aster).is_file()):
            parser.error(f"Code_Aster launcher {args.aster!r} not found; "
                         "activate aster-mpi or use --prepare-only")
        indices = range(1, len(sizes)+1) if args.mesh_index is None else (args.mesh_index,)
        for index in indices:
            folder, command = prepare_lba(data, index)
            if not args.prepare_only:
                execute_lba(folder, command, args.aster)
        if not args.prepare_only:
            summarize_lba(data)
    if args.stage in ("figures", "all"):
        if args.mesh_index is not None:
            print("NOTE: figures compare all available completed meshes")
        from plot_results import draw_figures, draw_lba_convergence
        draw_figures(data, materials)
        draw_lba_convergence()


if __name__ == "__main__":
    main()
