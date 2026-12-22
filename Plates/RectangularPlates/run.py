#!/usr/bin/env python3
"""Edit parameters.json and run one stage for one mesh or all meshes."""
import argparse
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from generate_mesh import generate_mesh, divisions
from model import active_modes, location, riks_data, validate
from pivot_tracking import add_pivot_columns

ROOT = Path(__file__).resolve().parent
STEMS = dict(lba="Plate_LA_LBA", imperfection="Plate_Imperfection", riks="Plate_Riks")
MED = dict(lba=["Plate_LA.med", "Plate_LBA.med"], imperfection=["Plate_Imperfect.med"],
           riks=["Plate_Riks.med"])
OUTPUTS = dict(lba=["Plate_LA_stress.csv", "Plate_LA_reactions.csv", "Plate_LBA_modes.csv"],
               imperfection=["Plate_Imperfect.mail", "Plate_Imperfection.json"],
               riks=["Plate_Riks_trajectory.csv"])


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False)+"\n",
                    encoding="utf-8")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def completed(folder, inputs, stage):
    """Check the exact input files and the outputs consumed by later stages."""
    manifest = folder/"completed.json"
    if folder.is_symlink() or not manifest.is_file():
        return False
    try:
        saved = json.loads(manifest.read_text())
        if saved["inputs"] != inputs:
            return False
        names = OUTPUTS[stage]+MED[stage]
        for name in names:
            path = folder/name
            if not path.is_file() or path.stat().st_size != saved["sizes"][name]:
                return False
        if any(digest(folder/name) != sha for name,sha in inputs.items()):
            return False
        return all(digest(folder/name) == saved["checksums"][name] for name in names)
    except (OSError, ValueError, KeyError, TypeError):
        return False


def inputs_for(p, stage, index, folder, tmp):
    """Prepare the perfect mesh, verify prerequisites and write solver inputs."""
    stem = STEMS[stage]
    mesh = tmp/"shell.mail"
    stats = generate_mesh(mesh, p, index)
    case = dict(geometry=p["geometry"], boundary_conditions=p["boundary_conditions"],
                reference_loading=p["reference_loading"],
                E_MN_m2=p["material"]["E_MN_m2"],
                nu=p["material"]["nu"], mesh=stats, perfect_mesh_sha256=digest(mesh))
    if stage == "lba":
        case["lba_num_modes"] = p["lba_num_modes"]
    elif stage == "imperfection":
        selected = active_modes(p)
        if not selected:
            raise ValueError("Use a nonzero modal amplitude for the imperfection stage")
        lba = verified(p, "lba", index)
        table = read_csv(lba/"Plate_LBA_modes.csv")
        available = {int(r["positive_mode"]):int(r["NUME_ORDRE"])
                     for r in table if r["positive_mode"]}
        if any(m["mode_positive"] not in available for m in selected):
            raise ValueError("Requested positive mode missing. Check Plate_LBA_modes.csv")
        med = lba/"Plate_LBA.med"
        case.update(modal_sources=[dict(m,lba_order=available[m["mode_positive"]])
                                   for m in selected],
                    lba_med=os.path.relpath(med, folder), lba_med_sha256=digest(med))
    elif stage == "riks":
        case.update(riks_data(p))
        case["modes"] = active_modes(p)
        if case["modes"]:
            imp = verified(p, "imperfection", index)
            shutil.copyfile(imp/"Plate_Imperfect.mail", mesh)
            case["imperfection"] = json.loads((imp/"Plate_Imperfection.json").read_text())
        if p["riks"]["matrix_symmetry"] == "SYM":
            case["pivot_script_sha256"] = digest(ROOT/"pivot_tracking.py")

    dump(tmp/"case.json", case)
    dump(tmp/"mesh.json", stats)
    shutil.copyfile(ROOT/(stem+".comm"), tmp/(stem+".comm"))
    res = p["resources"]
    export = (f"P time_limit {res['time_limit_s']}\nP memory_limit {res['memory_limit_MB']}\n"
              f"P ncpus {res['ncpus']}\nP mpi_nbcpu {res['mpi_nbcpu']}\n"
              f"F comm {stem}.comm D 1\nF mess {stem}.mess R 6\n")
    for unit, filename in enumerate(MED[stage], 80):
        export += f"F rmed {filename} R {unit}\n"
    (tmp/(stem+".export")).write_text(export, encoding="ascii")
    # Execution resources are recorded but do not change the mechanical problem.
    return {key:digest(tmp/key) for key in ("shell.mail","case.json",stem+".comm")}


def verified(p, stage, index):
    """Never mix new parameters or modal files with stale upstream results."""
    folder = location(ROOT, p, stage, index)
    message = f"Missing or outdated result. Run --stage {stage} --mesh-index {index}"
    if not folder.is_dir():
        raise FileNotFoundError(message)
    with tempfile.TemporaryDirectory() as tmp:
        inputs = inputs_for(p, stage, index, folder, Path(tmp))
    if not completed(folder, inputs, stage):
        raise ValueError(message)
    return folder


def critical_factor(p, index):
    """Elastic reference for this exact mesh, independent of the imperfection."""
    folder = verified(p, "lba", index)
    modes = read_csv(folder/"Plate_LBA_modes.csv")
    first = [float(m["load_factor"]) for m in modes if m["positive_mode"] == "1"]
    if len(first) != 1 or not math.isfinite(first[0]) or first[0] <= 0:
        raise ValueError(f"Expected one positive LBA reference (positive_mode=1) in {folder}")
    return first[0]


def normalized_trajectory(folder, critical):
    """Keep the signed load history, including the initial state and unloading."""
    rows = read_csv(folder/"Plate_Riks_trajectory.csv")
    if not rows:
        raise ValueError(f"Empty Riks trajectory in {folder}")
    for row in rows:
        row["LPF_cr"] = critical
        row["LPF_over_LPF_cr"] = float(row["LPF"])/critical
    return rows


def write_trajectory(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def execute(tmp, p, stage, solver, inputs, critical):
    stem = STEMS[stage]
    with (tmp/(stem+".log")).open("w") as log:
        subprocess.run([solver, stem+".export"], cwd=tmp, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    if stage == "riks":
        if p["riks"]["matrix_symmetry"] == "SYM":
            add_pivot_columns(tmp, stem)
        rows = normalized_trajectory(tmp, critical)
        write_trajectory(tmp/"Plate_Riks_trajectory.csv", rows)
    sizes = {}
    for name in OUTPUTS[stage]+MED[stage]:
        size = (tmp/name).stat().st_size
        if not size:
            raise ValueError("Empty result "+name)
        sizes[name] = size
        if name.endswith(".csv"):
            rows = read_csv(tmp/name)
            if not rows:
                raise ValueError("Missing data in "+name)
            for row in rows:
                for key, value in row.items():
                    if key in ("component", "support") or (key=="positive_mode" and value==""):
                        continue
                    if not value or not math.isfinite(float(value)):
                        raise ValueError("Invalid data in "+name)
    if stage == "lba":
        if len(read_csv(tmp/"Plate_LA_stress.csv")) != 3 or len(read_csv(tmp/"Plate_LA_reactions.csv")) != 3:
            raise ValueError("Missing stress or reaction checks")
    if stage == "riks":
        data = read_csv(tmp/"Plate_Riks_trajectory.csv")
        orders = [int(row["step_order"]) for row in data]
        if orders != sorted(set(orders)) or orders[0] != 0:
            raise ValueError("Invalid step orders")
        if len(data) < 2:
            raise ValueError("No Riks increment after the initial state")
        # AUTO can finish normally at max_steps before reaching the arc target.
        reached = float(data[-1]["arc_length_m"])
        target = p["riks"]["total_arc_length_m"]
        if reached < target and not math.isclose(reached, target, rel_tol=1.e-7):
            print(f"INFO: {len(data)-1} Riks increments, arc length {reached:g} m "
                  f"of {target:g} m requested", flush=True)
    elif stage == "imperfection":
        shape = json.loads((tmp/"Plate_Imperfection.json").read_text())
        if not 0 < shape["max_abs_w_m"] < math.inf:
            raise ValueError("Invalid imperfection")
    dump(tmp/"completed.json", dict(inputs=inputs, sizes=sizes,
         checksums={name:digest(tmp/name) for name in sizes}))


def install(tmp, target):
    """Promote a checked folder, restoring the previous one on rename failure."""
    marker = "case.json" if target.name.endswith("_inputs") else "completed.json"
    if target.is_symlink() or (target.exists() and not (target/marker).is_file()):
        raise ValueError(f"Refusing to replace unmanaged folder {target}")
    backup = tmp.with_name(tmp.name+".previous")
    if target.exists():
        target.rename(backup)
    try:
        tmp.rename(target)
    except OSError:
        if backup.exists():
            backup.rename(target)
        raise
    if backup.exists():
        shutil.rmtree(backup)


def run_stage(p, stage, index, solver, prepare_only=False, force=False):
    target = location(ROOT, p, stage, index)
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.parent.resolve() != target.parent:
        raise ValueError("Refusing a redirected results path")
    # Staging is a sibling, so the relative MED path also works after promotion.
    tmp = Path(tempfile.mkdtemp(prefix="."+target.name+"-", dir=target.parent))
    try:
        inputs = inputs_for(p, stage, index, target, tmp)
        if prepare_only:
            preview = target.with_name(target.name+"_inputs")
            install(tmp, preview)
            print("PREPARED", preview.relative_to(ROOT))
            return
        if not force and completed(target, inputs, stage):
            print("REUSED", target.relative_to(ROOT))
            return
        if not solver:
            raise FileNotFoundError("run_aster not found. Activate aster-mpi or use --prepare-only")
        if target.exists():
            if not (target/"completed.json").is_file():
                raise ValueError(f"Unmanaged target {target}")
            reason = "--force" if force else "changed inputs or damaged files"
            print("RECALCULATING", target.name, reason, flush=True)
        critical = critical_factor(p, index) if stage == "riks" else None
        print("RUNNING", target.relative_to(ROOT), flush=True)
        try:
            execute(tmp, p, stage, solver, inputs, critical)
        except Exception:
            failed = tmp.with_name("failed"+tmp.name)
            tmp.rename(failed)
            print("FAILED, see", failed)
            raise
        install(tmp, target)
        print("SOLVED", target.relative_to(ROOT))
    finally:
        if tmp.exists():
            shutil.rmtree(tmp)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=[*STEMS,"figures","convergence"], default="lba")
    parser.add_argument("--mesh-index", type=int)
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--aster", default="run_aster")
    parser.add_argument("--analysis", choices=["lba","riks"], help="Postprocessing only")
    args = parser.parse_args()
    p = json.loads((ROOT/"parameters.json").read_text(encoding="utf-8"))
    json.dumps(p, allow_nan=False)
    validate(p)
    count = len(p["mesh"]["elements_short_side"])
    indices = range(1,count+1) if args.mesh_index is None else [args.mesh_index]
    if args.mesh_index is not None and not 1 <= args.mesh_index <= count:
        parser.error(f"Mesh index must be in 1..{count}")

    if args.stage not in STEMS:
        if args.prepare_only or args.force:
            parser.error("Plotting does not run the solver")
        from plot_results import report
        which = args.analysis or ("lba" if args.stage=="convergence" else "riks")
        folders = []
        trajectories = {}
        for i in indices:
            if args.mesh_index is None and not location(ROOT,p,which,i).exists():
                continue
            folder = verified(p, which, i)
            folders.append(folder)
            if which == "riks":
                # Also support previously archived CSVs without changing their checksums.
                trajectories[folder] = normalized_trajectory(folder, critical_factor(p, i))
        if not folders:
            parser.error("No results for the selected analysis")
        report(p, which, folders, args.stage, trajectories)
        if args.stage == "figures":
            for folder, rows in trajectories.items():
                write_trajectory(folder.parent/"figures"/(folder.name+"_trajectory.csv"), rows)
        return
    if args.analysis or (args.prepare_only and args.force):
        parser.error("Check --analysis, --force and --prepare-only")
    solver = shutil.which(args.aster)
    base = location(ROOT,p,"lba").parent
    base.mkdir(exist_ok=True, parents=True)
    for index in indices:
        nx, ny = divisions(p,index)
        with (base/f".mesh-{index}-{nx}x{ny}.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            run_stage(p, args.stage, index, os.path.abspath(solver) if solver else None,
                      args.prepare_only, args.force)


if __name__ == "__main__":
    main()
