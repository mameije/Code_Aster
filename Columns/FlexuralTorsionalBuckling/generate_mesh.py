"""Build a conforming COQUE_3D / QUAD9 mesh of an open channel column.

The X axis follows the column; the web is at Y=0, and the flanges
extend toward positive Y. All plates are represented by midsurfaces.
The end plates are thin, elastic, and share nodes with the channel.
"""
from __future__ import annotations

import math
from pathlib import Path


def axis_nodes(breaks: list[float], target: float) -> list[float]:
    """Return QUAD9 corner/midside stations, preserving every break."""
    values = [breaks[0]]
    for start, end in zip(breaks, breaks[1:]):
        if end <= start:
            raise ValueError("Axis intervals must be strictly increasing")
        count = max(1, math.ceil((end - start) / target))
        for k in range(1, 2 * count + 1):
            values.append(start + (end - start) * k / (2 * count))
    return values


def generate_mesh(path: Path, geometry: dict, target: float) -> dict:
    """Write the Aster .mail file and return mesh metadata."""
    L = float(geometry["length_m"])
    b = float(geometry["flange_width_m"])
    a = float(geometry["web_half_height_m"])
    tf = float(geometry["flange_thickness_m"])
    tw = float(geometry["web_thickness_m"])
    ratio = float(geometry["end_plate_thickness_ratio_to_web"])
    if not all(math.isfinite(v) and v > 0 for v in (L, b, a, tf, tw, ratio, target)):
        raise ValueError("All dimensions and the element size must be positive")
    if tf >= a or tw >= b:
        raise ValueError("Thickness is too large for the channel midsurfaces")

    # Thin-wall area and centroid: two flanges at Y in [0,b], web at Y=0.
    A = 2 * b * tf + 2 * a * tw
    yc = b * b * tf / A
    x_values = axis_nodes([0., L / 2, L], target)
    y_values = axis_nodes([0., yc, b], target)
    z_values = axis_nodes([-a, 0., a], target)
    nx = (len(x_values) - 1) // 2
    ny = (len(y_values) - 1) // 2
    nz = (len(z_values) - 1) // 2

    nodes: dict[tuple[float, float, float], str] = {}
    coords: list[tuple[str, float, float, float]] = []

    def node(x: float, y: float, z: float) -> str:
        key = (round(x, 12), round(y, 12), round(z, 12))
        if key not in nodes:
            name = f"N{len(nodes) + 1}"
            nodes[key] = name
            coords.append((name, *key))
        return nodes[key]

    elements: list[tuple[str, str, list[str]]] = []
    groups_ma: dict[str, list[str]] = {
        name: [] for name in
        ("FLANGE_TOP", "WEB", "FLANGE_BOTTOM", "END_PLATE_A", "END_PLATE_B")
    }

    def surface(name: str, u_count: int, v_count: int, grid) -> None:
        """Add conforming QUAD9 elements to one midsurface."""
        for i in range(u_count):
            for j in range(v_count):
                u, v = 2 * i, 2 * j
                ij = ((u, v), (u+2, v), (u+2, v+2), (u, v+2),
                      (u+1, v), (u+2, v+1), (u+1, v+2),
                      (u, v+1), (u+1, v+1))
                eid = f"Q{len(elements) + 1}"
                elements.append((eid, name, [grid(*p) for p in ij]))
                groups_ma[name].append(eid)

    surface("FLANGE_TOP", nx, ny,
            lambda i,j: node(x_values[i], y_values[j], a))
    surface("WEB", nx, nz,
            lambda i,j: node(x_values[i], 0., z_values[j]))
    surface("FLANGE_BOTTOM", nx, ny,
            lambda i,j: node(x_values[i], y_values[j], -a))
    for side, x in (("A", 0.), ("B", L)):
        surface("END_PLATE_" + side, ny, nz,
                lambda i,j,xx=x: node(xx, y_values[i], z_values[j]))

    # SEG3 elements on each end of the three longitudinal plates.
    segments: list[tuple[str, str, list[str]]] = []
    for side, x in (("A", 0.), ("B", L)):
        for name, positions, point in (
            ("TOP_FLANGE", y_values, lambda y: (y, a)),
            ("WEB_EDGE", z_values, lambda z: (0., z)),
            ("BOTTOM_FLANGE", y_values, lambda y: (y, -a)),
        ):
            group = name + "_" + side
            groups_ma[group] = []
            for j in range((len(positions) - 1) // 2):
                n1 = node(x, *point(positions[2*j]))
                n2 = node(x, *point(positions[2*j+2]))
                nm = node(x, *point(positions[2*j+1]))
                sid = f"S{len(segments) + 1}"
                segments.append((sid, group, [n1, n2, nm]))
                groups_ma[group].append(sid)

    # The centroid is a QUAD9 *corner* of both transverse end plates.
    ref_a = node(0., yc, 0.)
    ref_b = node(L, yc, 0.)
    # The centroid belongs only to the transverse end plate. Its DRX is
    # the weakly stabilized drilling rotation (normal to the end plate).
    # Use the web/end-plate intersection for the physical torsional restraint:
    # DRX is in the longitudinal web midsurface, rather than normal to it.
    twist_a = node(0., 0., 0.)
    twist_b = node(L, 0., 0.)
    xmid = L / 2
    probe_top = node(xmid, b, a)
    probe_web = node(xmid, 0., 0.)
    probe_bottom = node(xmid, b, -a)

    # QUAD9 central interpolation nodes do not carry translations in COQUE_3D.
    translations = {n for _, _, conn in elements for n in conn[:8]}
    for name in (ref_a, ref_b, twist_a, twist_b,
                 probe_top, probe_web, probe_bottom):
        if name not in translations:
            raise RuntimeError("A support or stress probe is a center-only QUAD9 node")
    groups_no = {
        "REF_A": [ref_a], "REF_B": [ref_b],
        "TWIST_A": [twist_a], "TWIST_B": [twist_b],
        "MID_TOP": [probe_top], "MID_WEB": [probe_web],
        "MID_BOTTOM": [probe_bottom],
        # LONG_ARC uses only physical translational nodes, in mesh order.
        "PILOT_NODES": [name for name, *_ in coords if name in translations],
    }
    groups_ma["SHELL"] = [eid for eid, _, _ in elements]

    def write_group(stream, keyword, name, names) -> None:
        stream.write(f"{keyword} NOM={name}\n")
        for k in range(0, len(names), 8):
            stream.write(" " + " ".join(names[k:k+8]) + "\n")
        stream.write("FINSF\n")

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="ascii", newline="\n") as out:
        out.write("TITRE\n Brush channel COQUE_3D QUAD9\nFINSF\nCOOR_3D\n")
        for name, x, y, z in coords:
            out.write(f"{name} {x:.15g} {y:.15g} {z:.15g}\n")
        out.write("FINSF\nQUAD9\n")
        for eid, _, conn in elements:
            out.write(f"{eid} " + " ".join(conn[:4]) + "\n "+
                      " ".join(conn[4:]) + "\n")
        out.write("FINSF\nSEG3\n")
        for sid, _, conn in segments:
            out.write(sid + " " + " ".join(conn) + "\n")
        out.write("FINSF\n")
        for name, members in groups_ma.items():
            write_group(out, "GROUP_MA", name, members)
        for name, members in groups_no.items():
            write_group(out, "GROUP_NO", name, members)
        out.write("FIN\n")

    return {
        "target_element_size_m": target,
        "nx": nx, "ny": ny, "nz": nz,
        "num_quad9": len(elements), "num_nodes": len(nodes),
        "num_seg3": len(segments),
        "pilot_nodes_with_translations": len(translations),
        "quad9_center_only_nodes_excluded": len(coords) - len(translations),
        "max_axial_size_m": max(x_values[i+2]-x_values[i] for i in range(0,len(x_values)-2,2)),
        "max_flange_size_m": max(y_values[i+2]-y_values[i] for i in range(0,len(y_values)-2,2)),
        "max_web_size_m": max(z_values[i+2]-z_values[i] for i in range(0,len(z_values)-2,2)),
        "section_area_m2": A,
        "centroid_y_m": yc, "centroid_z_m": 0.,
        "end_plate_thickness_m": ratio*tw,
        "ref_a": ref_a, "ref_b": ref_b,
        "twist_a": twist_a, "twist_b": twist_b,
        "stress_probe_nodes": {"top": probe_top, "web": probe_web, "bottom": probe_bottom},
    }