# -*- coding: utf-8 -*-
"""Graficos independientes de las trayectorias Riks de columnas.

Reutiliza las convenciones de Verification/C03: tipografias Latin Modern,
estados archivados en orden de continuacion y cambios de inercia delimitados
por sus dos estados convergidos. Nunca invoca Code_Aster ni modifica CSV.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# ---------------------------------------------------------------------
# Opciones graficas: editar aqui, sin modificar los resultados del MEF.
# Tamano de figura en pulgadas; grosores y marcadores en puntos.
# ---------------------------------------------------------------------
FONT_INCREASE_PT = 2
FONT_FAMILY = "Latin Modern Roman"
MATH_FONTSET = "cm"
CAPTION_FONT_SIZE_PT = 10
SVG_FONT_TYPE = "path"   # Usar "none" para conservar texto en el SVG.
POINT_SIZE_PT = 2.0
LINE_WIDTH_PT = 1.5
TRANSITION_POINT_SIZE_PT = 4.0
TRANSITION_LINE_WIDTH_PT = 1.0
TRANSITION_COLOR = "black"
FIGSIZE_COMPARISON = (7.2, 4.8)
FIGSIZE_INERTIA_PER_PANEL = (6.5, 5.0)
PNG_DPI = 300
OUTPUT_FORMATS = ("svg",)  # Se pueden agregar "pdf" y/o "png".
STUDIES = (
    ("perfect", "Perfect", "#0072B2", "--"),
    ("imperfect", "Imperfect", "#009E73", "-."),
)
INERTIA_COLORS = ("#009E73", "#E69F00", "#D55E00", "#CC79A7", "#0072B2")
VARIABLES = (
    ("arc_length_m", r"Nominal arc-length parameter $s/L$ (-)", "arc"),
    ("shortening_m", r"Axial shortening $\delta/L$ (-)", "shortening"),
    ("uy_mid_m", r"Midspan displacement $u_y(L/2)/L$ (-)", "mid"),
)
REQUIRED_COLUMNS = ("step_order", "P_MN") + tuple(v[0] for v in VARIABLES)


def read_csv(path: Path) -> list[dict[str, str]]:
    """Leer solamente estados archivados; nunca ordenar ni interpolar."""
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if not set(REQUIRED_COLUMNS).issubset(reader.fieldnames or ()):
            missing = set(REQUIRED_COLUMNS) - set(reader.fieldnames or ())
            raise ValueError(f"Columnas ausentes en {path}: {sorted(missing)}")
        return list(reader)


def selected_lba_reference(index: int, case: dict, size_m: float,
                           riks_folder: Path) -> tuple[int, float]:
    """Use the stored positive LBA mode, not the solver's NUME_ORDRE.

    The reference must belong to the same elastic geometry, load and
    perfect mesh as this Riks trajectory (also for imperfect runs).
    No Euler or first-mode fallback is permitted.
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
            "Falta el LBA de la misma malla para normalizar Riks: "
            + ", ".join(missing)
            + f". Ejecutar python3 run.py --stage lba --mesh-index {index}"
        )

    reference_case = json.loads(case_path.read_text(encoding="utf-8"))
    reference_mesh = json.loads(mesh_path.read_text(encoding="utf-8"))
    physical_keys = (
        "length_m", "E_MN_m2", "nu", "flange_thickness_m",
        "web_thickness_m", "end_plate_thickness_m",
        "reference_force_MN", "shell_area_m2", "shell_Iy_m4",
        "shell_Iz_m4",
    )
    for key in physical_keys:
        if not math.isclose(float(case[key]), float(reference_case[key]),
                            rel_tol=1e-10, abs_tol=1e-12):
            raise ValueError(f"LBA y Riks incompatibles en {key}")
    if not math.isclose(
        float(reference_mesh["element_size_target_m"]), size_m,
        rel_tol=0, abs_tol=1e-12
    ):
        raise ValueError("LBA y Riks usan diferentes tamanos de malla")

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
        raise ValueError("La malla perfecta usada por Riks difiere del LBA")

    with csv_path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        required_fields = {"positive_mode", "critical_load_MN", "load_factor"}
        if not required_fields.issubset(reader.fieldnames or ()):
            raise ValueError(f"Columnas LBA ausentes en {csv_path}")
        rows = list(reader)
    mode = int(case["mode_positive"])
    matches = [row for row in rows if int(row["positive_mode"]) == mode]
    if len(matches) != 1:
        raise ValueError(
            f"Modo positivo {mode} ausente o duplicado en {csv_path}"
        )
    critical = float(matches[0]["critical_load_MN"])
    factor = float(matches[0]["load_factor"])
    if not all(math.isfinite(x) and x > 0 for x in (critical, factor)):
        raise ValueError(f"Carga critica LBA invalida para modo {mode}")
    if not math.isclose(critical, factor * float(case["reference_force_MN"]),
                        rel_tol=1e-8, abs_tol=1e-12):
        raise ValueError("Carga critica y factor LBA inconsistentes")
    return mode, critical


def load_curve(index: int, model: str, shape: str, label: str,
               color: str, style: str) -> dict | None:
    folder = ROOT / "results" / "riks" / model / shape / f"M{index:02d}"
    path = folder / "Column_Riks_trajectory.csv"
    if not path.is_file():
        return None
    data = read_csv(path)
    if not data:
        raise ValueError(f"Trayectoria vacia: {path}")
    case_file, mesh_file = folder / "case.json", folder / "mesh.json"
    if not case_file.is_file() or not mesh_file.is_file():
        raise FileNotFoundError(f"Falta case.json o mesh.json junto a {path}")
    case = json.loads(case_file.read_text(encoding="utf-8"))
    mesh = json.loads(mesh_file.read_text(encoding="utf-8"))
    if case["material_model"].lower() != model:
        raise ValueError(f"Modelo constitutivo incompatible: {path}")
    alpha = float(case["amplitude_over_L"])
    if (shape == "perfect" and alpha != 0.) or (shape == "imperfect" and alpha == 0.):
        raise ValueError(f"Tipo de geometria incompatible: {path}")

    orders = [int(row["step_order"]) for row in data]
    if any(b <= a for a, b in zip(orders, orders[1:])):
        raise ValueError(f"Ordenes Riks duplicados o no crecientes: {path}")
    size = float(mesh["element_size_target_m"])
    length = float(case["length_m"])
    if not all(math.isfinite(v) and v > 0 for v in (size, length)):
        raise ValueError(f"Longitud o tamano de malla invalidos en {folder}")
    mode, critical = selected_lba_reference(index, case, size, folder)
    loads = [float(row["P_MN"]) / critical for row in data]
    abscissas = {
        key: [float(row[key]) / length for row in data]
        for key, _, _ in VARIABLES
    }
    if not all(math.isfinite(v) for seq in (loads, *abscissas.values()) for v in seq):
        raise ValueError(f"Valores no finitos en {path}")

    counts = None
    if "negative_eigenvalues" in data[0]:
        counts = [int(row["negative_eigenvalues"]) for row in data]
        if any(n < 0 for n in counts):
            raise ValueError(f"Inercia fisica negativa en {path}")
    else:
        print(f"INERCIA NO DISPONIBLE: {path}", flush=True)
    return dict(
        label=label, shape=shape, color=color, style=style,
        case=case, size_m=size, x=abscissas, y=loads, counts=counts,
        mode_positive=mode, critical_load_mn=critical,
    )


def check_compatible(curves: list[dict]) -> float:
    """Impedir superponer calculos con distinta geometria o material."""
    first = curves[0]
    base = first["case"]
    model = base["material_model"]
    keys = (
        "length_m", "E_MN_m2", "nu", "flange_thickness_m",
        "web_thickness_m", "end_plate_thickness_m",
        "reference_force_MN", "shell_area_m2", "shell_Iy_m4",
        "shell_Iz_m4",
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
            raise ValueError("Modos positivos LBA distintos entre trayectorias")
        if not math.isclose(curve["critical_load_mn"],
                            first["critical_load_mn"],
                            rel_tol=1e-10, abs_tol=1e-12):
            raise ValueError("Referencias Pcr,LBA distintas entre trayectorias")
        if other["material_model"] != model:
            raise ValueError("No se pueden comparar distintas leyes constitutivas")
        # COQUE_NCOU influye en la respuesta elastoplastica, no solo en la salida.
        n1 = base["riks"].get("coque_ncou", 1)
        n2 = other["riks"].get("coque_ncou", 1)
        if n1 != n2:
            raise ValueError("COQUE_NCOU diferente entre las trayectorias")
        for key in keys:
            if not math.isclose(float(base[key]), float(other[key]),
                                rel_tol=1e-10, abs_tol=1e-12):
                raise ValueError(
                    f"Datos incompatibles entre perfecta e imperfecta: {key}")
        if not math.isclose(first["size_m"], curve["size_m"],
                            rel_tol=0, abs_tol=1e-12):
            raise ValueError("No se pueden superponer mallas de distinto tamano")
    return first["size_m"]


def read_curves(index: int, model: str) -> tuple[list[dict], float]:
    curves = []
    for shape, label, color, style in STUDIES:
        curve = load_curve(index, model, shape, label, color, style)
        if curve is not None:
            curves.append(curve)
    if not curves:
        raise FileNotFoundError(
            f"M{index:02d}: no hay trayectorias Riks para {model.upper()}")
    return curves, check_compatible(curves)


def configure_matplotlib():
    """Latin Modern Roman en texto y Computer Modern en matematicas."""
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
            f"No se encuentra {FONT_FAMILY!r}; instalar fonts-lmodern "
            "o modificar FONT_FAMILY al inicio del archivo.") from None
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
    ax.set_ylabel(r"Normalized load $P/P_{\mathrm{cr,LBA}}^{(k)}$ (-)")
    ax.axhline(0, color="0.65", linewidth=0.7)
    ax.grid(True, alpha=0.25)
    ax.set_axisbelow(True)


def save_figure(plt, fig, model: str, stem: str) -> None:
    dest = ROOT / "results" / "plots" / model
    dest.mkdir(parents=True, exist_ok=True)
    for extension in OUTPUT_FORMATS:
        path = dest / f"{stem}.{extension}"
        fig.savefig(path, dpi=PNG_DPI, bbox_inches="tight")
        print(f"FIGURA: {path}", flush=True)
    plt.close(fig)


def draw(curves: list[dict], index: int, model: str,
         mesh_size_m: float, profile: str) -> None:
    """Tres comparaciones y, cuando hay datos, tres figuras de inercia."""
    from matplotlib.lines import Line2D
    plt = configure_matplotlib()
    size_mm = mesh_size_m * 1000.
    title = f"{profile} — Inelastic Buckling · Mesh Size = {size_mm:g} mm"
    inertia_title = (
        f"{profile} — Tangent stiffness inertia · Mesh Size = {size_mm:g} mm")
    ncou = curves[0]["case"]["riks"].get("coque_ncou", 1)
    mode = curves[0]["mode_positive"]
    critical = curves[0]["critical_load_mn"]
    caption = (f"Material: {model.upper()} | COQUE_NCOU: {ncou}"
               + rf" | $k={mode}$, $P_{{\mathrm{{cr,LBA}}}}^{{(k)}}"
                 rf"=\mathrm{{{critical:.6g}}}$ MN")
    imperfect = next((c for c in curves if c["shape"] == "imperfect"), None)
    if imperfect is not None:
        caption += (rf" | Initial imperfection: "
                    rf"$e_0/L=\mathrm{{{imperfect['case']['amplitude_over_L']:.6g}}}$")

    for key, xlabel, suffix in VARIABLES:
        # Una figura por abscisa con ambas trayectorias disponibles.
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

        # Misma abscisa; un panel por trayectoria, limites comunes.
        # Los intervalos con cambio de inercia se dibujan en negro
        # entre dos estados archivados: NO se interpola el punto critico.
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
    """Procesar mallas disponibles, sin ejecutar ni borrar calculos."""
    params = json.loads((ROOT / "parameters.json").read_text(encoding="utf-8"))
    sizes = params["mesh"]["element_sizes_m"]
    model = params["riks"]["material_model"].lower()
    if model not in ("elastic", "bilinear", "smooth"):
        raise ValueError(f"Modelo constitutivo no admitido: {model}")
    count = 0
    for index in indices:
        if not 1 <= index <= len(sizes):
            raise ValueError(f"Indice de malla fuera de rango: {index}")
        try:
            curves, size = read_curves(index, model)
        except FileNotFoundError as exc:
            if explicit:
                raise
            print(f"OMITIDO: {exc}", flush=True)
            continue
        draw(curves, index, model, size, params["geometry"]["profile"])
        count += 1
    if count == 0:
        raise FileNotFoundError(
            f"No hay trayectorias Riks disponibles para {model.upper()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh-index", type=int, default=None,
                        help="Malla Mxx; omitido equivale a todas")
    args = parser.parse_args()
    cfg = json.loads((ROOT / "parameters.json").read_text(encoding="utf-8"))
    sizes = cfg["mesh"]["element_sizes_m"]
    indices = (range(1, len(sizes) + 1) if args.mesh_index is None
               else (args.mesh_index,))
    if any(not 1 <= i <= len(sizes) for i in indices):
        parser.error("--mesh-index fuera de rango")
    draw_selected(indices, explicit=args.mesh_index is not None)
