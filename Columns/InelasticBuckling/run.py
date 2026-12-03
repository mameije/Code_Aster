#!/usr/bin/env python3
"""Ejemplo HEB 200 de Code_Aster: pandeo LBA y torsion elastica.

  python3 run.py --stage lba --mesh-index 1
  python3 run.py --stage torsion --mesh-index 2
  python3 run.py --stage torsion --mesh-index 2 --prepare-only
"""
from __future__ import annotations
import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
from generate_mesh import generate_mesh

ROOT=Path(__file__).resolve().parent


def read_parameters()->dict:
    p=json.loads((ROOT/"parameters.json").read_text(encoding="utf-8"))
    if p["units"]!="MN-m-s":
        raise ValueError("This example requires MN-m-s")
    g,m=p["geometry"],p["material"]
    for key in ("width_m","height_m","flange_thickness_m",
                "web_thickness_m","length_m"):
        if not 0<float(g[key])<math.inf:
            raise ValueError("Invalid geometry parameter: "+key)
    if g["end_conditions"]!="nodal supports at ends without diaphragms":
        raise ValueError("Unexpected support idealization")
    ext=g.get("end_extension_fraction")
    if ext is None or not math.isfinite(float(ext)) or not 0.<=float(ext)<0.5:
        raise ValueError("geometry.end_extension_fraction debe estar entre 0 y 0.5")
    ratio=g.get("end_plate_thickness_ratio_to_web")
    if ratio is None or not math.isfinite(float(ratio)) or float(ratio)<0.:
        raise ValueError("geometry.end_plate_thickness_ratio_to_web debe ser no negativo y finito")
    if float(ext)>0. and float(ratio)>0.:
        raise ValueError("No combinar prolongaciones y chapas de cierre en este ensayo")
    bc=p.get("boundary_conditions",{})
    for key in ("restrain_warping_at_a","restrain_warping_at_b"):
        if type(bc.get(key)) is not bool:
            raise ValueError("boundary_conditions."+key+" debe ser booleano")
    if not (0<float(m["E_MN_m2"])<math.inf and -1<float(m["nu"])<0.5):
        raise ValueError("Invalid elastic material")
    counts=p.get("mesh",{}).get("axial_elements",[])
    if not counts or any(type(n) is not int or n<2 for n in counts):
        raise ValueError("mesh.axial_elements must list integers >= 2")
    for key in ("flange_width_elements","web_height_elements"):
        if type(p["mesh"].get(key)) is not int or p["mesh"][key]<2:
            raise ValueError("mesh."+key+" must be an integer >= 2")
    if type(p["lba_num_modes"]) is not int or p["lba_num_modes"]<1:
        raise ValueError("lba_num_modes must be a positive integer")
    if not 0<float(p["reference_force_MN"])<math.inf:
        raise ValueError("Invalid reference force")
    torque=p.get("torsion_test",{}).get("torque_MNm")
    if torque is None or not (0<float(torque)<math.inf):
        raise ValueError("torsion_test.torque_MNm debe ser positivo y finito")
    for key in ("ncpus","mpi_nbcpu","memory_limit_MB","time_limit_s"):
        if type(p["resources"][key]) is not int or p["resources"][key]<1:
            raise ValueError("Invalid resource: "+key)
    return p


def reference(p:dict)->dict:
    """Euler references for the modeled three-plate shell section."""
    g=p["geometry"]
    b,h,tf,tw=(float(g[k]) for k in
        ("width_m","height_m","flange_thickness_m","web_thickness_m"))
    length=float(g["length_m"])
    hw=h-tf
    zf=hw/2
    area=2*b*tf+tw*hw
    iy=2*(b*tf*zf*zf+b*tf**3/12)+tw*hw**3/12
    iz=2*tf*b**3/12+hw*tw**3/12
    e=p["material"]["E_MN_m2"]
    return {
        "length_m":length,"shell_area_m2":area,
        "shell_Iy_m4":iy,"shell_Iz_m4":iz,
        "Euler_weak_MN":math.pi**2*e*min(iy,iz)/length**2,
        "Euler_strong_MN":math.pi**2*e*max(iy,iz)/length**2}


def prepare(p:dict,index:int,stage:str)->Path:
    folder=ROOT/"results"/stage/f"M{index:02d}"
    if folder.is_symlink():
        raise RuntimeError("Refusing to replace a result symlink")
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    r=reference(p)
    g=p["geometry"]
    # Las chapas de cierre son exclusivas del LA/LBA; el ensayo de
    # torsion mantiene sus diafragmas originales sin chapas adicionales.
    extension_fraction=(float(g["end_extension_fraction"]) if stage=="lba" else 0.)
    plate_thickness=(float(g["web_thickness_m"])*
                     float(g["end_plate_thickness_ratio_to_web"])
                     if stage=="lba" else 0.)
    stats=generate_mesh(folder/"shell.mail",r["length_m"],g,{
        "axial_elements":p["mesh"]["axial_elements"][index-1],
        "flange_width_elements":p["mesh"]["flange_width_elements"],
        "web_height_elements":p["mesh"]["web_height_elements"]},
        end_extension_fraction=extension_fraction,
        end_plate_thickness_m=plate_thickness)
    case={
        **r,"E_MN_m2":p["material"]["E_MN_m2"],"nu":p["material"]["nu"],
        "flange_thickness_m":g["flange_thickness_m"],
        "web_thickness_m":g["web_thickness_m"],
        "reference_force_MN":p["reference_force_MN"],
        "lba_num_modes":p["lba_num_modes"],
        "boundary_conditions":p["boundary_conditions"],
        "end_extension_fraction_each_end":extension_fraction,
        "extension_length_m":stats["extension_length_m"],
        "end_plate_thickness_m":plate_thickness,
        "sections":stats["sections"]}
    if stage=="torsion":
        b,h,tf,tw=(float(g[k]) for k in
            ("width_m","height_m","flange_thickness_m","web_thickness_m"))
        G=float(p["material"]["E_MN_m2"])/(2.*(1.+float(p["material"]["nu"])))
        J=(2.*b*tf**3+(h-tf)*tw**3)/3.
        case.update(torque_MNm=float(p["torsion_test"]["torque_MNm"]),
                    G_MN_m2=G,J_SV_thin_m4=J)
    (folder/"case.json").write_text(json.dumps(case,indent=2)+"\n",encoding="utf-8")
    (folder/"mesh.json").write_text(json.dumps(stats,indent=2)+"\n",encoding="utf-8")
    stem="Column_TORSION" if stage=="torsion" else "Column_LA_LBA"
    shutil.copy2(ROOT/(stem+".comm"),folder/(stem+".comm"))
    res=p["resources"]
    med_files=("F rmed Column_TORSION.med R 80\n" if stage=="torsion" else
               "F rmed Column_LA.med R 80\nF rmed Column_LBA.med R 81\n")
    export=(
        f"P time_limit {res['time_limit_s']}\n"
        f"P memory_limit {res['memory_limit_MB']}\n"
        f"P ncpus {res['ncpus']}\n"
        f"P mpi_nbcpu {res['mpi_nbcpu']}\n"
        f"F comm {stem}.comm D 1\n"
        f"F mess {stem}.mess R 6\n"
        f"{med_files}")
    (folder/(stem+".export")).write_text(export,encoding="utf-8")
    print(f"PREPARED: M{index:02d} | {stats['num_elements']} QUAD9 | "
          f"{stats['num_nodes']} nodes | {folder}",flush=True)
    return folder


def execute(folder:Path,solver:str,stage:str)->None:
    cmd=shutil.which(solver) or (solver if Path(solver).is_file() else None)
    if cmd is None:
        raise FileNotFoundError("Code_Aster launcher not found: "+solver)
    stem="Column_TORSION" if stage=="torsion" else "Column_LA_LBA"
    logfile=folder/(stem+".log")
    with logfile.open("w",encoding="utf-8") as stream:
        status=subprocess.run([cmd,stem+".export"],cwd=folder,
            stdout=stream,stderr=subprocess.STDOUT,check=False).returncode
    if status:
        raise RuntimeError(f"Code_Aster returned {status}; inspect {logfile}")
    expected="Column_TORSION_J.csv" if stage=="torsion" else "Column_LBA_modes.csv"
    if not (folder/expected).is_file():
        raise RuntimeError("Falta "+expected+"; revisar "+str(logfile))
    print("SOLVED:",folder,flush=True)


def main()->None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage",choices=("lba","torsion"),default="lba")
    parser.add_argument("--mesh-index",type=int,default=None)
    parser.add_argument("--prepare-only",action="store_true")
    parser.add_argument("--aster",default="run_aster")
    args=parser.parse_args()
    p=read_parameters()
    counts=p["mesh"]["axial_elements"]
    if args.mesh_index is not None and not 1<=args.mesh_index<=len(counts):
        parser.error(f"--mesh-index must be between 1 and {len(counts)}")
    if not args.prepare_only and not (shutil.which(args.aster) or Path(args.aster).is_file()):
        parser.error("run_aster not found; activate Code_Aster or use --prepare-only")
    indices=range(1,len(counts)+1) if args.mesh_index is None else (args.mesh_index,)
    for index in indices:
        folder=prepare(p,index,args.stage)
        if not args.prepare_only:
            execute(folder,args.aster,args.stage)


if __name__=="__main__":
    main()
