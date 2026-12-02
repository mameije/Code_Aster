#!/usr/bin/env python3
"""Analytical preflight for the HEB 200 InelasticBuckling example.

The solver stages are not implemented yet. This program only evaluates
elastic Euler references and a constitutively smooth steel model.

Usage:
    python3 run.py --stage preflight --material all
    python3 run.py --stage preflight --material rounded_steel
    python3 run.py --stage figures --material all
    python3 run.py --stage all --material all

The --stage and --material options follow the conventions of CodeAster-Verification.
At present, `all` means only the implemented analytical stages, not Code_Aster.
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
    for key in ("area_m2", "Iy_m4", "Iz_m4"):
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


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("preflight", "figures", "all"),
                        default="all", help=(
                            "preflight: analytical references and constitutive table; "
                            "figures: plots from existing analytical results; "
                            "all: the two implemented analytical stages (no FE solver)"))
    parser.add_argument("--material", choices=("elastic", "rounded_steel", "all"),
                        default="all", help="Material model(s) to evaluate")
    args = parser.parse_args()
    data = load_parameters()
    materials = ("elastic", "rounded_steel") if args.material == "all" else (args.material,)
    if args.stage in ("preflight", "all"):
        for selected in materials:
            run_preflight(data, selected)
    if args.stage in ("figures", "all"):
        # Figures, as in Verification, are postprocessing only and never
        # invoke Code_Aster or remove an existing numerical result.
        from plot_results import draw_figures
        draw_figures(data, materials)


if __name__ == "__main__":
    main()
