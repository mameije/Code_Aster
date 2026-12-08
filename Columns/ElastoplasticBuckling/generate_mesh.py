# -*- coding: utf-8 -*-
"""Conforming QUAD9 I-section mesh for the COQUE_3D column.

The top flange, web, and bottom flange share nodes at their intersections.
Optional transverse end plates share their intersection nodes with the
longitudinal plates. Rolled-section fillets are intentionally omitted.
"""
from __future__ import annotations

import math
from pathlib import Path


def generate_mesh(path: Path, length_m: float, section: dict, mesh: dict,
                  end_plate_thickness_m: float = 0.0) -> dict:
    b = float(section["width_m"])
    h = float(section["height_m"])
    tf = float(section["flange_thickness_m"])
    tw = float(section["web_thickness_m"])
    target_size = float(mesh["element_size_m"])
    if not all(math.isfinite(v) and v > 0 for v in
               (b, h, tf, tw, length_m, target_size)):
        raise ValueError("Invalid dimensions or target element size")
    if 2 * tf >= h or tw >= b:
        raise ValueError("Invalid plate thicknesses")
    if not math.isfinite(end_plate_thickness_m) or end_plate_thickness_m < 0:
        raise ValueError("End-plate thickness must be finite and nonnegative")

    # Derive all QUAD9 subdivisions from one target size. The ceiling
    # guarantees that no element edge is larger than the requested size.
    # At least two QUAD9 per span retain a useful cross-sectional mesh.
    nx = max(2, math.ceil(length_m / target_size))
    ny = max(2, math.ceil(b / target_size))
    nz = max(2, math.ceil((h - tf) / target_size))

    # Each QUAD9 has two nodes per element side.
    x_nodes = [length_m * i / (2 * nx) for i in range(2 * nx + 1)]
    zf = (h - tf) / 2

    nodes = {}
    coords = []

    def node(x, y, z):
        key = tuple(round(float(v), 12) for v in (x, y, z))
        if key not in nodes:
            nodes[key] = f"N{len(nodes) + 1}"
            coords.append((nodes[key], *key))
        return nodes[key]

    elements = {}
    end_a, end_b = set(), set()

    # Three longitudinal COQUE_3D midsurfaces.
    for group, count, orientation in (
        ("FLANGE_TOP", ny, 1),
        ("WEB", nz, 0),
        ("FLANGE_BOTTOM", ny, -1),
    ):
        def grid(i, j):
            x = x_nodes[i]
            if orientation:
                return node(x, -b / 2 + b * j / (2 * count), orientation * zf)
            return node(x, 0.0, -zf + 2 * zf * j / (2 * count))

        for j in range(2 * count + 1):
            end_a.add(grid(0, j))
            end_b.add(grid(2 * nx, j))

        for j in range(count):
            for i in range(nx):
                a, c = 2 * i, 2 * j
                conn = [
                    grid(a, c), grid(a + 2, c), grid(a + 2, c + 2),
                    grid(a, c + 2), grid(a + 1, c),
                    grid(a + 2, c + 1), grid(a + 1, c + 2),
                    grid(a, c + 1), grid(a + 1, c + 1),
                ]
                elements[f"Q{len(elements) + 1}"] = (group, conn)

    # Optional transverse COQUE_3D plates, conforming along all intersections.
    # The consuming analysis assigns the physical shell thickness.
    cap_elements_per_end = ny * nz if end_plate_thickness_m > 0 else 0
    if cap_elements_per_end:
        for side, x in (("A", 0.0), ("B", length_m)):
            group = "END_PLATE_" + side
            cap_nodes = set()

            def cap_grid(i, j):
                name = node(
                    x,
                    -b / 2 + b * i / (2 * ny),
                    -zf + 2 * zf * j / (2 * nz),
                )
                cap_nodes.add(name)
                return name

            for j in range(nz):
                for i in range(ny):
                    a, c = 2 * i, 2 * j
                    conn = [
                        cap_grid(a, c), cap_grid(a + 2, c),
                        cap_grid(a + 2, c + 2), cap_grid(a, c + 2),
                        cap_grid(a + 1, c), cap_grid(a + 2, c + 1),
                        cap_grid(a + 1, c + 2), cap_grid(a, c + 1),
                        cap_grid(a + 1, c + 1),
                    ]
                    elements[f"Q{len(elements) + 1}"] = (group, conn)
            (end_a if side == "A" else end_b).update(cap_nodes)

    ref_a = node(0, 0, 0)
    ref_b = node(length_m, 0, 0)
    if ref_a not in end_a or ref_b not in end_b:
        raise RuntimeError("Central web nodes REF_A/REF_B are missing")

    # SEG3 axial loads act on the original longitudinal-plate edges.
    segments = {}
    edge_groups = {}
    for side, x in (("A", 0.0), ("B", length_m)):
        for prefix, count in (("TOP_FLANGE", ny), ("WEB_EDGE", nz),
                              ("BOTTOM_FLANGE", ny)):
            group = f"{prefix}_{side}"
            edge_groups[group] = []

            def boundary_node(j):
                if prefix == "WEB_EDGE":
                    return node(x, 0.0, -zf + 2 * zf * j / (2 * count))
                y = -b / 2 + b * j / (2 * count)
                return node(x, y, zf if prefix == "TOP_FLANGE" else -zf)

            for j in range(count):
                seg = f"S{len(segments) + 1}"
                segments[seg] = (
                    boundary_node(2 * j),
                    boundary_node(2 * j + 2),
                    boundary_node(2 * j + 1),
                )
                edge_groups[group].append(seg)

    # Geometric node coordinates at the end sections can be used by
    # an analysis to define its own boundary conditions.
    coords_by_name = {name: (x, y, z) for name, x, y, z in coords}
    sections = {}
    for side, ref, node_set in (
        ("A", ref_a, end_a), ("B", ref_b, end_b)
    ):
        sections[side] = {
            "reference_node": ref,
            "nodes": [
                {"name": name, "y_m": coords_by_name[name][1],
                 "z_m": coords_by_name[name][2]}
                for name in sorted(node_set, key=lambda n: int(n[1:]))
            ],
        }

    surface_groups = ["FLANGE_TOP", "WEB", "FLANGE_BOTTOM"]
    if cap_elements_per_end:
        surface_groups.extend(("END_PLATE_A", "END_PLATE_B"))
    groups_ma = {
        group: [eid for eid, (part, _) in elements.items() if part == group]
        for group in surface_groups
    }
    groups_ma["SHELL"] = list(elements)
    groups_ma.update(edge_groups)
    # COQUE_3D/QUAD9 central nodes have no DX/DY/DZ degrees of freedom.
    # LONG_ARC must therefore use only the eight perimeter nodes of
    # each QUAD9, never its ninth (central) interpolation node.
    # A node shared by multiple elements is included just once.
    translational_nodes = {
        nodal_name for _, connectivity in elements.values()
        for nodal_name in connectivity[:8]
    }
    center_only_nodes = {
        connectivity[8] for _, connectivity in elements.values()
    } - translational_nodes
    pilot_nodes = [
        name for name, _, _, _ in coords if name in translational_nodes
    ]
    if not pilot_nodes or any(name in center_only_nodes for name in pilot_nodes):
        raise RuntimeError("LONG_ARC pilot group contains non-translational nodes")

    # Read-only global transverse displacement monitor for weak-axis flexure.
    mid_web = node(length_m / 2., 0., 0.)
    if mid_web not in translational_nodes:
        raise RuntimeError("Midspan web center has no COQUE_3D translational DOFs")
    if ref_a not in translational_nodes or ref_b not in translational_nodes:
        raise RuntimeError("The axial monitoring nodes must carry translations")
    groups_no = {
        "REF_A": [ref_a],
        "REF_B": [ref_b],
        "MID_WEB": [mid_web],
        # Pilotage selects the available translations; it adds no restraint.
        "PILOT_NODES": pilot_nodes,
    }

    def write_group(stream, keyword, name, ids):
        stream.write(f"{keyword} NOM={name}\n")
        for i in range(0, len(ids), 8):
            stream.write(" " + " ".join(ids[i:i + 8]) + "\n")
        stream.write("FINSF\n")

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="ascii", newline="\n") as out:
        out.write("TITRE\n HEB 200 COQUE3D QUAD9\nFINSF\nCOOR_3D\n")
        for name, x, y, z in coords:
            out.write(f"{name} {x:.15g} {y:.15g} {z:.15g}\n")
        out.write("FINSF\nQUAD9\n")
        for eid, (_, conn) in elements.items():
            out.write(f"{eid} " + " ".join(conn[:4]) + "\n "
                      + " ".join(conn[4:]) + "\n")
        out.write("FINSF\nSEG3\n")
        for eid, conn in segments.items():
            out.write(f"{eid} " + " ".join(conn) + "\n")
        out.write("FINSF\n")
        for group, ids in groups_ma.items():
            write_group(out, "GROUP_MA", group, ids)
        for group, ids in groups_no.items():
            write_group(out, "GROUP_NO", group, ids)
        out.write("FIN\n")

    return {
        "num_elements": len(elements),
        "num_nodes": len(nodes),
        "num_edge_segments": len(segments),
        "edge_groups": {name: len(ids) for name, ids in edge_groups.items()},
        "element_size_target_m": target_size,
        "axial_elements": nx,
        "flange_width_elements": ny,
        "web_height_elements": nz,
        "element_axial_size_m": length_m / nx,
        "element_flange_size_m": b / ny,
        "element_web_size_m": (h - tf) / nz,
        "mesh_x_min_m": 0.0,
        "mesh_x_max_m": length_m,
        "load_support_sections_x_m": [0.0, length_m],
        "end_plate_thickness_m": end_plate_thickness_m,
        "end_plate_elements_each_end": cap_elements_per_end,
        "end_a_nodes": len(end_a),
        "end_b_nodes": len(end_b),
        "ref_a": ref_a,
        "ref_b": ref_b,
        "mid_web": mid_web,
        "mid_web_coordinates_m": [length_m / 2., 0., 0.],
        "pilot_nodes_with_translations": len(pilot_nodes),
        "quad9_center_only_nodes_excluded": len(center_only_nodes),
        "sections": sections,
        "topology": "Conforming QUAD9 longitudinal plates and optional end plates",
        "note": "Three longitudinal I-section surfaces; optional conforming transverse end plates.",
    }
