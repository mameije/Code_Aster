"""Physical data used in each analysis, folder names and thin-plate references."""
from decimal import Decimal
from math import isfinite, pi
from generate_mesh import EDGES, divisions

STRESSES = ("sigma_x_MPa", "sigma_y_MPa", "tau_xy_MPa")


def number(x, scale=1):
    d = Decimal(str(x))*scale
    return format(d.normalize(), "f") if d else "0"


def active_modes(p):
    modes = p["imperfection"]["modes"]
    numbers = [m["mode_positive"] for m in modes]
    if (any(type(n) != int or n < 1 for n in numbers)
            or len(set(numbers)) != len(numbers)):
        raise ValueError("Use unique positive mode numbers")
    return sorted([m for m in modes if m["amplitude_over_h"] != 0],
                  key=lambda m: m["mode_positive"])


def analysis(p):
    law = p["riks"]["material_model"]
    return ("G" if law == "ELASTIC" else "GM") + ("NIA" if active_modes(p) else "NA")


def location(root, p, stage, index=None):
    g, mat = p["geometry"], p["material"]
    dims = "x".join(number(g[k], 1000) for k in ("a_m", "b_m", "thickness_m"))
    bc = "".join(p["boundary_conditions"][k] for k in EDGES)
    sx, sy, txy = (number(p["reference_loading"][key]) for key in STRESSES)
    loads = f"Sx{sx}_Sy{sy}_Txy{txy}_MPa"
    elastic = "E"+number(mat["E_MN_m2"])+"_nu"+number(mat["nu"])
    path = root / "results" / (dims+"_"+bc) / loads / elastic
    if stage == "lba":
        path /= "LA_LBA"
    else:
        if stage == "imperfection":
            path /= "IMP"
        else:
            path /= analysis(p)
            law = p["riks"]["material_model"]
            if law == "BILINEAR":
                v = mat["bilinear"]
                path /= "BILINEAR_fy"+number(v["yield_stress_MN_m2"])+"_Et"+number(v["tangent_modulus_MN_m2"])
            elif law == "SMOOTH":
                v = mat["smooth"]
                path /= ("SMOOTH_fp"+number(v["proportional_limit_MN_m2"])
                         +"_fy"+number(v["proof_stress_MN_m2"])
                         +"_ep"+number(v["proof_plastic_strain"])+"_n"+number(v["exponent"]))
        if active_modes(p):
            path /= "_".join("M%d_h%s" % (m["mode_positive"], number(m["amplitude_over_h"]))
                             for m in active_modes(p))
    if index is None:
        return path
    nx, ny = divisions(p, index)
    return path / f"M{index:02d}_{nx}x{ny}"


def validate(p):
    if p["units"] != "MN-m-s":
        raise ValueError("Use MN-m-s")
    g, m = p["geometry"], p["material"]
    if any(g[k] <= 0 for k in ("a_m","b_m","thickness_m")) or not (
            m["E_MN_m2"] > 0 and -1 < m["nu"] < 0.5):
        raise ValueError("Invalid dimensions or elastic constants")
    bc = [p["boundary_conditions"][k] for k in EDGES]
    if any(s not in ("S","F","C") for s in bc):
        raise ValueError("Edges must be S, F or C")
    if bc.count("F") >= 3 and "C" not in bc:
        raise ValueError("Unrestrained rigid rotation")
    q = p.get("reference_loading")
    if "loading" in p or not isinstance(q, dict) or set(q) != set(STRESSES):
        raise ValueError("Use reference_loading in MPa with keys " + ", ".join(STRESSES))
    if any(type(v) not in (int, float) or not isfinite(v) for v in q.values()):
        raise ValueError("Reference stresses must be finite numbers in MPa")
    if not any(q.values()):
        raise ValueError("At least one reference stress must be nonzero")
    ns = p["mesh"]["elements_short_side"]
    if not ns or any(type(n)!=int or n<4 or n%4 for n in ns) or sorted(set(ns)) != ns:
        raise ValueError("Use increasing multiples of 4 on the short side")
    for k in ("time_limit_s", "memory_limit_MB", "ncpus", "mpi_nbcpu"):
        if type(p["resources"][k]) != int or p["resources"][k] < 1:
            raise ValueError("Invalid resource: "+k)
    if type(p["lba_num_modes"]) != int or p["lba_num_modes"] < 1:
        raise ValueError("Positive integer lba_num_modes required")


def riks_data(p):
    r, m = p["riks"], p["material"]
    law = r["material_model"]
    data = dict(material_model=law, riks=r, analysis=analysis(p))
    if law == "BILINEAR":
        v = m["bilinear"]
        if v["yield_stress_MN_m2"] <= 0 or not 0 <= v["tangent_modulus_MN_m2"] < m["E_MN_m2"]:
            raise ValueError("Check bilinear yield stress and tangent")
        data.update(v)
    elif law == "SMOOTH":
        v = m["smooth"]
        sy, proof = v["proportional_limit_MN_m2"], v["proof_stress_MN_m2"]
        offset, n = v["proof_plastic_strain"], v["exponent"]
        if not (0 < sy < proof and offset > 0 and n > 0):
            raise ValueError("Check smooth material")
        coeff = offset*m["E_MN_m2"]/sy * (sy/(proof-sy))**n
        if not isfinite(coeff) or coeff <= 0:
            raise ValueError("Invalid ECRO_PUIS coefficient")
        data.update(smooth_proportional_limit_MN_m2=sy, smooth_power_exponent=n,
                    smooth_power_coefficient=coeff, smooth=v)
    elif law != "ELASTIC":
        raise ValueError("Use ELASTIC, BILINEAR or SMOOTH")
    if r["step_mode"] not in ("AUTO","FIXED") or r["matrix_symmetry"] not in ("SYM","NONSYM"):
        raise ValueError("Check step mode and matrix symmetry")
    total = r["total_arc_length_m"]
    if not (0 < r["min_arc_step_m"] <= r["initial_arc_step_m"] <= r["max_arc_step_m"] < total
            and 0 < r["fixed_arc_step_m"] < total and r["arc_scale_factor"] > 0
            and r["relative_residual_tolerance"] > 0 and r["step_increase_percent"] >= 0):
        raise ValueError("Check Riks steps, scaling and tolerance")
    for k in ("max_steps","max_newton_iterations","fast_newton_iterations",
              "coque_ncou","failure_subdivision_count","failure_subdivision_levels"):
        if type(r[k]) != int or r[k] < 1:
            raise ValueError("Invalid Riks integer: "+k)
    if r["failure_subdivision_count"] < 2:
        raise ValueError("Use at least two subdivisions")
    if r["step_mode"] == "FIXED" and total/r["fixed_arc_step_m"] > r["max_steps"]:
        raise ValueError("Insufficient steps")
    return data


def reference(p):
    """First positive thin-plate factor for the teaching cases, or None."""
    g, mat = p["geometry"], p["material"]
    a, b, h = g["a_m"], g["b_m"], g["thickness_m"]
    x, y, t = (p["reference_loading"][k] for k in STRESSES)
    nu = mat["nu"]
    sigma_e = pi**2*mat["E_MN_m2"]*(h/b)**2/(12*(1-nu**2))
    bc = "".join(p["boundary_conditions"][k] for k in EDGES)
    if bc == "SSSF" and a == 2*b and nu == 0.30 and x < 0 and y == t == 0:
        return 0.6681*sigma_e/(-x)
    if bc != "SSSS":
        return None
    if x == y == 0 and a == b:
        return 9.325*sigma_e/abs(t)   # 16 x 16 Ritz comparison
    if t == 0 and x < 0 and ((a == 2*b and y == 0) or a == b):
        # VN1 and square VN2. Restrict the comparison to the study ratios.
        if y/x in (0, 1, -1) or abs(y/x+3/7) < 1.e-12:
            candidates = []
            for m in (1, 2):
                r = (m*b/a)**2
                if -x*r-y > 0:
                    candidates.append(sigma_e*(r+1)**2/(-x*r-y))
            return min(candidates)
    return None
