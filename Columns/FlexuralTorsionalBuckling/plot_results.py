# -*- coding: utf-8 -*-
"""Plot archived channel Riks trajectories and tangent inertia.

No solver calls, CSV edits, interpolation or sorting of path points.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

from run import shape_id

ROOT = Path(__file__).resolve().parent

# ---------------------------------------------------------------------
# Plot settings: edit here without changing the FE results.
# Figure size in inches; line widths and markers in points.
# ---------------------------------------------------------------------
FONT_INCREASE_PT = 2
FONT_FAMILY = "Latin Modern Roman"
MATH_FONTSET = "cm"
CAPTION_FONT_SIZE_PT = 10
SVG_FONT_TYPE = "path"   # Use "none" to preserve text in SVG.
POINT_SIZE_PT = 2.0
LINE_WIDTH_PT = 1.5
TRANSITION_POINT_SIZE_PT = 4.0
TRANSITION_LINE_WIDTH_PT = 1.0
TRANSITION_COLOR = "black"
FIGSIZE_COMPARISON = (7.2, 4.8)
FIGSIZE_INERTIA_PER_PANEL = (6.5, 5.0)
PNG_DPI = 300
OUTPUT_FORMATS = ("svg",)  # Add "pdf" and/or "png" if needed.
CURVE_COLORS = ("#0072B2", "#009E73", "#D55E00", "#CC79A7", "#E69F00")
CURVE_STYLES = ("--", "-.", "-", ":")
INERTIA_COLORS = ("#009E73", "#E69F00", "#D55E00", "#CC79A7", "#0072B2")
VARIABLES = (
    ("arc_length_m", r"Nominal arc-length parameter $s/L$ (-)", "arc"),
    ("shortening_m", r"Axial shortening $\delta/L$ (-)", "shortening"),
    ("uy_mid_m", r"Midspan displacement $u_y(L/2)/L$ (-)", "uy"),
    ("uz_mid_m", r"Midspan displacement $u_z(L/2)/L$ (-)", "uz"),
    ("drx_mid_rad", r"Local midspan web rotation $\varphi_x$ (rad)", "rotation"),
)
REQUIRED_COLUMNS = ("step_order", "P_MN") + tuple(v[0] for v in VARIABLES)


def read_csv(path: Path) -> list[dict[str, str]]:
    """Read archived states only; never reorder or interpolate."""
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if not set(REQUIRED_COLUMNS).issubset(reader.fieldnames or ()):
            missing = set(REQUIRED_COLUMNS) - set(reader.fieldnames or ())
            raise ValueError(f"Missing columns in {path}: {sorted(missing)}")
        return list(reader)


def selected_lba_reference(index: int, case: dict, size_m: float,
                           riks_folder: Path) -> tuple[int, float]:
    """Use positive LBA mode 1, not the solver's NUME_ORDRE.

    The reference must belong to the same elastic geometry, load and
    perfect mesh as this Riks trajectory (also for imperfect runs).
    No analytical or incompatible LBA fallback is permitted.
    """
    source = ROOT / "results" / "lba" / f"M{index:02d}"
    csv_path = source / "Column_LBA_modes.csv"
    case_path = source / "case.json"
    mesh_path = source / "mesh.json"
    shell_path = source / "shell.mail"
    required = (csv_path, case_path, mesh_path, shell_path)
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            "Missing matching LBA reference: "
            + ", ".join(missing)
            + f". Run python3 run.py --stage lba --mesh-index {index}"
        )

    reference_case = json.loads(case_path.read_text(encoding="utf-8"))
    reference_mesh = json.loads(mesh_path.read_text(encoding="utf-8"))
    physical_keys = (
        "length_m", "E_MN_m2", "nu", "flange_thickness_m",
        "web_thickness_m", "end_plate_thickness_m",
        "reference_force_MN", "section_area_m2", "centroid_y_m",
    )
    for key in physical_keys:
        if not math.isclose(float(case[key]), float(reference_case[key]),
                            rel_tol=1e-10, abs_tol=1e-12):
            raise ValueError(f"LBA and Riks differ in {key}")
    if not math.isclose(
        float(reference_mesh["target_element_size_m"]), size_m,
        rel_tol=0, abs_tol=1e-12
    ):
        raise ValueError("LBA and Riks mesh sizes differ")

    def sha256(path: Path) -> str:
        return hashlib.sha256(path.read_bytes()).hexdigest()

    # In an imperfect case, run.py retains the perfect-mesh fingerprint.
    # In a perfect case, the Riks mesh itself must match LBA exactly.
    expected_mesh = case.get("perfect_mesh_sha256")
    if expected_mesh is None:
        perfect_riks_mesh = riks_folder / "shell.mail"
        if not perfect_riks_mesh.is_file():
            raise FileNotFoundError(str(perfect_riks_mesh))
        expected_mesh = sha256(perfect_riks_mesh)
    if sha256(shell_path) != expected_mesh:
        raise ValueError("Riks perfect mesh differs from LBA")
    actual_mesh = sha256(riks_folder / "shell.mail")
    if actual_mesh != case.get("input_mesh_sha256", expected_mesh):
        raise ValueError("Riks input mesh differs from its recorded fingerprint")

    with csv_path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        required_fields = {"positive_mode", "critical_load_MN", "load_factor"}
        if not required_fields.issubset(reader.fieldnames or ()):
            raise ValueError(f"Missing LBA columns in {csv_path}")
        rows = list(reader)
    mode = 1  # Common elastic reference, independent of the imperfection basis.
    matches = [row for row in rows if int(row["positive_mode"]) == mode]
    if len(matches) != 1:
        raise ValueError(
            f"Positive mode {mode} missing or duplicated in {csv_path}"
        )
    critical = float(matches[0]["critical_load_MN"])
    factor = float(matches[0]["load_factor"])
    if not all(math.isfinite(x) and x > 0 for x in (critical, factor)):
        raise ValueError(f"Invalid LBA critical load for mode {mode}")
    if not math.isclose(critical, factor * float(case["reference_force_MN"]),
                        rel_tol=1e-8, abs_tol=1e-12):
        raise ValueError("Inconsistent LBA load and factor")
    return mode, critical


def load_curve(index: int, model: str, shape: str, label: str,
               color: str, style: str) -> dict | None:
    folder = ROOT / "results" / "riks" / model / shape / f"M{index:02d}"
    path = folder / "Column_Riks_trajectory.csv"
    if not path.is_file():
        return None
    data = read_csv(path)
    if not data:
        raise ValueError(f"Empty trajectory: {path}")
    case_file, mesh_file = folder / "case.json", folder / "mesh.json"
    if not case_file.is_file() or not mesh_file.is_file():
        raise FileNotFoundError(f"Missing case.json or mesh.json next to {path}")
    case = json.loads(case_file.read_text(encoding="utf-8"))
    mesh = json.loads(mesh_file.read_text(encoding="utf-8"))
    if case["material_model"].lower() != model:
        raise ValueError(f"Incompatible material model: {path}")
    modes = case["imperfection_modes"]
    if (case["shape_id"] != shape or
            shape_id(modes, case["imperfection_id"]) != shape):
        raise ValueError(f"Inconsistent geometry identifier: {path}")
    if modes:
        label = case["imperfection_id"] + " — " + ", ".join(
            f"M{m['mode_positive']} ({m['amplitude_over_L']:+.12g})" for m in modes)
    else:
        label = "P00 — Perfect"

    orders = [int(row["step_order"]) for row in data]
    if any(b <= a for a, b in zip(orders, orders[1:])):
        raise ValueError(f"Duplicate or nonincreasing Riks orders: {path}")
    size = float(mesh["target_element_size_m"])
    length = float(case["length_m"])
    if not all(math.isfinite(v) and v > 0 for v in (size, length)):
        raise ValueError(f"Invalid length or mesh size in {folder}")
    mode, critical = selected_lba_reference(index, case, size, folder)
    loads = [float(row["P_MN"]) / critical for row in data]
    abscissas = {
        key: [float(row[key]) / (1. if key == "drx_mid_rad" else length) for row in data]
        for key, _, _ in VARIABLES
    }
    if not all(math.isfinite(v) for seq in (loads, *abscissas.values()) for v in seq):
        raise ValueError(f"Nonfinite values in {path}")

    counts = None
    if "negative_eigenvalues" in data[0]:
        counts = [int(row["negative_eigenvalues"]) for row in data]
        if any(n < 0 for n in counts):
            raise ValueError(f"Invalid negative inertia count in {path}")
    else:
        print(f"INERTIA UNAVAILABLE: {path}", flush=True)
    return dict(
        label=label, shape=shape, color=color, style=style,
        case=case, size_m=size, x=abscissas, y=loads, counts=counts,
        mode_positive=mode, critical_load_mn=critical,
    )


def check_compatible(curves: list[dict]) -> float:
    """Do not overlay incompatible geometry or materials."""
    first = curves[0]
    base = first["case"]
    model = base["material_model"]
    keys = (
        "length_m", "E_MN_m2", "nu", "flange_thickness_m",
        "web_thickness_m", "end_plate_thickness_m",
        "reference_force_MN", "section_area_m2", "centroid_y_m",
    )
    if model == "SMOOTH":
        keys += (
            "smooth_proportional_limit_MN_m2", "smooth_proof_stress_MN_m2",
            "smooth_proof_plastic_strain", "smooth_power_exponent",
            "smooth_power_coefficient",
        )
    elif model == "BILINEAR":
        keys += ("yield_stress_MN_m2", "tangent_modulus_MN_m2")
    for curve in curves[1:]:
        other = curve["case"]
        if curve["mode_positive"] != first["mode_positive"]:
            raise ValueError("Different LBA reference modes")
        if not math.isclose(curve["critical_load_mn"],
                            first["critical_load_mn"],
                            rel_tol=1e-10, abs_tol=1e-12):
            raise ValueError("Different LBA reference loads")
        if other["material_model"] != model:
            raise ValueError("Different constitutive laws cannot be overlaid")
        # COQUE_NCOU affects the mechanical response, not just output.
        n1 = base["riks"].get("coque_ncou", 1)
        n2 = other["riks"].get("coque_ncou", 1)
        if n1 != n2:
            raise ValueError("Different COQUE_NCOU values")
        for key in keys:
            if not math.isclose(float(base[key]), float(other[key]),
                                rel_tol=1e-10, abs_tol=1e-12):
                raise ValueError(
                    f"Incompatible trajectory data: {key}")
        if not math.isclose(first["size_m"], curve["size_m"],
                            rel_tol=0, abs_tol=1e-12):
            raise ValueError("Different mesh sizes cannot be overlaid")
    return first["size_m"]


def read_curves(index: int, model: str) -> tuple[list[dict], float]:
    curves = []
    root = ROOT / "results" / "riks" / model
    folders = sorted(root.glob("*/M%02d/Column_Riks_trajectory.csv" % index))
    folders.sort(key=lambda path: path.parent.parent.name != "P00")
    for i, path in enumerate(folders):
        shape = path.parent.parent.name
        # Do not mix legacy hash-based runs with the new named cases.
        if shape == "perfect" or shape.startswith("imp_"):
            print(f"SKIPPED LEGACY CASE: {path.parent}", flush=True)
            continue
        curve = load_curve(index, model, shape, "Perfect",
            CURVE_COLORS[i % len(CURVE_COLORS)], CURVE_STYLES[i % len(CURVE_STYLES)])
        if curve is not None:
            curves.append(curve)
    if not curves:
        raise FileNotFoundError(
            f"M{index:02d}: no Riks trajectories for {model.upper()}")
    return curves, check_compatible(curves)


def configure_matplotlib():
    """Latin Modern Roman text and Computer Modern mathematics."""
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt, font_manager

    font_dir = Path("/usr/share/texmf/fonts/opentype/public/lm")
    for face in ("regular", "italic", "bold", "bolditalic"):
        font = font_dir / f"lmroman10-{face}.otf"
        if font.is_file():
            font_manager.fontManager.addfont(str(font))
    try:
        font_manager.findfont(FONT_FAMILY, fallback_to_default=False)
    except ValueError:
        raise RuntimeError(
            f"Cannot find {FONT_FAMILY!r}; install fonts-lmodern "
            "or change FONT_FAMILY at the top of the file.") from None
    plt.rcParams["font.family"] = "serif"
    plt.rcParams["font.serif"] = [FONT_FAMILY]
    plt.rcParams["font.style"] = "normal"
    plt.rcParams["text.usetex"] = False
    plt.rcParams["mathtext.fontset"] = MATH_FONTSET
    plt.rcParams["mathtext.default"] = "it"
    plt.rcParams["axes.unicode_minus"] = True
    plt.rcParams["svg.fonttype"] = SVG_FONT_TYPE
    keys = ("font.size", "axes.titlesize", "axes.labelsize",
            "xtick.labelsize", "ytick.labelsize", "legend.fontsize")
    plt.rcParams.update({
        key: font_manager.FontProperties(
            size=plt.rcParamsDefault[key]
        ).get_size_in_points() + FONT_INCREASE_PT
        for key in keys
    })
    return plt


def format_axes(ax, xlabel: str) -> None:
    ax.set_xlabel(xlabel)
    ax.set_ylabel(r"Normalized load $P/P_{\mathrm{cr,LBA}}^{(1)}$ (-)")
    ax.axhline(0, color="0.65", linewidth=0.7)
    ax.grid(True, alpha=0.25)
    ax.set_axisbelow(True)


def save_figure(plt, fig, model: str, stem: str) -> None:
    dest = ROOT / "results" / "plots" / model
    dest.mkdir(parents=True, exist_ok=True)
    for extension in OUTPUT_FORMATS:
        path = dest / f"{stem}.{extension}"
        fig.savefig(path, dpi=PNG_DPI, bbox_inches="tight")
        print(f"FIGURE: {path}", flush=True)
    plt.close(fig)


def draw(curves: list[dict], index: int, model: str,
         mesh_size_m: float, profile: str) -> None:
    """Five trajectory and, when available, five inertia figures."""
    from matplotlib.lines import Line2D
    plt = configure_matplotlib()
    size_mm = mesh_size_m * 1000.
    title = f"{profile} — Flexural-torsional buckling · Mesh Size = {size_mm:g} mm"
    inertia_title = (
        f"{profile} — Tangent stiffness inertia · Mesh Size = {size_mm:g} mm")
    ncou = curves[0]["case"]["riks"].get("coque_ncou", 1)
    mode = curves[0]["mode_positive"]
    critical = curves[0]["critical_load_mn"]
    caption = (f"Material: {model.upper()} | COQUE_NCOU: {ncou}"
               + rf" | $k={mode}$, $P_{{\mathrm{{cr,LBA}}}}^{{(k)}}"
                 rf"=\mathrm{{{critical:.6g}}}$ MN")
    for key, xlabel, suffix in VARIABLES:
        # One figure per abscissa with all available trajectories.
        fig, ax = plt.subplots(figsize=FIGSIZE_COMPARISON)
        for curve in curves:
            ax.plot(curve["x"][key], curve["y"], label=curve["label"],
                    color=curve["color"], linestyle=curve["style"],
                    linewidth=LINE_WIDTH_PT, marker="o",
                    markersize=POINT_SIZE_PT)
        format_axes(ax, xlabel)
        ax.set_title(title)
        ax.legend()
        fig.text(0.5, 0.02, caption, ha="center",
                 fontsize=CAPTION_FONT_SIZE_PT)
        fig.tight_layout(rect=(0, 0.055, 1, 1))
        save_figure(plt, fig, model, f"M{index:02d}_P_vs_{suffix}")

        # Same abscissa; one panel per trajectory with shared limits.
        # Inertia transition intervals are drawn in black
        # between archived states; no interpolation of the critical point.
        known = [c for c in curves if c["counts"] is not None]
        if not known:
            continue
        values = sorted({n for c in known for n in c["counts"]})
        cmap = plt.get_cmap("tab20")
        colors = {
            n: INERTIA_COLORS[n] if n < len(INERTIA_COLORS)
            else cmap((n - len(INERTIA_COLORS)) % cmap.N)
            for n in values
        }
        width = FIGSIZE_INERTIA_PER_PANEL[0] * len(curves)
        fig, axes = plt.subplots(
            1, len(curves), sharex=True, sharey=True, squeeze=False,
            figsize=(width, FIGSIZE_INERTIA_PER_PANEL[1]))
        for ax, curve in zip(axes[0], curves):
            x, y, ns = curve["x"][key], curve["y"], curve["counts"]
            if ns is None:
                ax.plot(x, y, color="0.55", linewidth=LINE_WIDTH_PT)
                ax.text(0.5, 0.95, "Inertia unavailable",
                        transform=ax.transAxes, ha="center", va="top")
            else:
                for i in range(1, len(x)):
                    if ns[i-1] == ns[i]:
                        ax.plot(x[i-1:i+1], y[i-1:i+1],
                                color=colors[ns[i]],
                                linewidth=LINE_WIDTH_PT)
                for n in sorted(set(ns)):
                    ids = [i for i, value in enumerate(ns) if value == n]
                    ax.plot([x[i] for i in ids], [y[i] for i in ids],
                            linestyle="none", marker="o", color=colors[n],
                            markersize=POINT_SIZE_PT)
                for i in range(1, len(ns)):
                    if ns[i-1] != ns[i]:
                        ax.plot(x[i-1:i+1], y[i-1:i+1],
                                color=TRANSITION_COLOR, linestyle="-",
                                linewidth=TRANSITION_LINE_WIDTH_PT,
                                marker="o",
                                markersize=TRANSITION_POINT_SIZE_PT,
                                markerfacecolor="none",
                                markeredgecolor=TRANSITION_COLOR,
                                zorder=5)
            format_axes(ax, xlabel)
            ax.set_title(curve["label"])
        handles = [
            Line2D([0], [0], color=colors[n], linewidth=2,
                   label=rf"$n_{{\mathrm{{-}}}}=\mathrm{{{n}}}$")
            for n in values
        ]
        handles.append(
            Line2D([0, 1], [0, 0], color=TRANSITION_COLOR,
                   linewidth=TRANSITION_LINE_WIDTH_PT, marker="o",
                   markersize=TRANSITION_POINT_SIZE_PT,
                   markerfacecolor="none", markeredgecolor=TRANSITION_COLOR,
                   label="Transition interval"))
        fig.suptitle(inertia_title)
        fig.legend(handles=handles, loc="lower center",
                   bbox_to_anchor=(0.5, 0.08),
                   ncol=min(len(handles), 6), numpoints=2)
        fig.text(0.5, 0.022, caption + " | Open circles bracket inertia changes.",
                 ha="center", fontsize=CAPTION_FONT_SIZE_PT)
        fig.tight_layout(rect=(0, 0.19, 1, 0.94))
        save_figure(plt, fig, model, f"M{index:02d}_inertia_vs_{suffix}")


def draw_selected(indices, explicit=False):
    """Plot available meshes without running or deleting analyses."""
    params = json.loads((ROOT / "parameters.json").read_text(encoding="utf-8"))
    sizes = params["mesh"]["element_sizes_m"]
    model = params["riks"]["material_model"].lower()
    if model not in ("elastic", "bilinear", "smooth"):
        raise ValueError(f"Unsupported material model: {model}")
    count = 0
    for index in indices:
        if not 1 <= index <= len(sizes):
            raise ValueError(f"Mesh index out of range: {index}")
        try:
            curves, size = read_curves(index, model)
        except FileNotFoundError as exc:
            if explicit:
                raise
            print(f"SKIPPED: {exc}", flush=True)
            continue
        draw(curves, index, model, size, "Channel section")
        count += 1
    if count == 0:
        raise FileNotFoundError(
            f"No Riks trajectories available for {model.upper()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh-index", type=int, default=None,
                        help="Mesh Mxx; omit for all")
    args = parser.parse_args()
    cfg = json.loads((ROOT / "parameters.json").read_text(encoding="utf-8"))
    sizes = cfg["mesh"]["element_sizes_m"]
    indices = (range(1, len(sizes) + 1) if args.mesh_index is None
               else (args.mesh_index,))
    if any(not 1 <= i <= len(sizes) for i in indices):
        parser.error("--mesh-index out of range")
    draw_selected(indices, explicit=args.mesh_index is not None)
