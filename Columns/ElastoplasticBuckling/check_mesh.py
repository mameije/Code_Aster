# -*- coding: utf-8 -*-
"""Solver-independent mesh checks for the QUAD9/Riks pilot group.

The structure follows Verification/C03/check_mesh.py: read the actual
generated ASTER mesh, inspect every QUAD9 connectivity, and verify
that LONG_ARC never requests translations at element-center nodes.

Run from Columns/ElastoplasticBuckling:
    python3 check_mesh.py
"""
from __future__ import annotations

import json
from pathlib import Path
import tempfile

from generate_mesh import generate_mesh


ROOT = Path(__file__).resolve().parent


def inspect_mail(path: Path) -> tuple[set[str], list[list[str]], dict[str, list[str]]]:
    """Read only node names, QUAD9 connectivities and GROUP_NO sections."""
    sections: dict[str, list[str]] = {}
    section = None
    for raw in path.read_text(encoding="ascii").splitlines():
        line = raw.strip()
        if line in ("COOR_3D", "QUAD9"):
            section = line
            sections[section] = []
        elif line.startswith("GROUP_NO NOM="):
            section = line.partition("=")[2]
            sections[section] = []
        elif line == "FINSF":
            section = None
        elif section is not None and line:
            sections[section].append(line)
    coords = {line.split()[0] for line in sections["COOR_3D"]}
    raw_elements = sections["QUAD9"]
    if len(raw_elements) % 2:
        raise ValueError("A QUAD9 element does not have its second connectivity line")
    elements = []
    for i in range(0, len(raw_elements), 2):
        first, second = raw_elements[i].split(), raw_elements[i + 1].split()
        if not first[0].startswith("Q"):
            raise ValueError("Invalid QUAD9 element name")
        conn = first[1:] + second
        if len(conn) != 9:
            raise ValueError("Invalid QUAD9 connectivity length")
        elements.append(conn)
    groups = {
        name: " ".join(content).split()
        for name, content in sections.items()
        if name not in ("COOR_3D", "QUAD9")
    }
    return coords, elements, groups


def check_one(parameters: dict, target_size: float,
              physical_end_plates: bool) -> dict:
    """Cross-check generated mesh groups against actual QUAD9 DOFs."""
    g = parameters["geometry"]
    end_thickness = (g["web_thickness_m"]
                     * g["end_plate_thickness_ratio_to_web"]
                     if physical_end_plates else 0.0)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "shell.mail"
        stats = generate_mesh(
            path, float(g["length_m"]), g,
            {"element_size_m": target_size},
            end_plate_thickness_m=end_thickness,
        )
        coords, elements, groups = inspect_mail(path)

    perimeter = {v for conn in elements for v in conn[:8]}
    internal = {conn[8] for conn in elements}
    center_only = internal - perimeter
    pilots = groups["PILOT_NODES"]
    assert len(coords) == stats["num_nodes"]
    assert len(elements) == stats["num_elements"]
    assert len(pilots) == len(set(pilots))
    assert all(v in coords for v in pilots)
    assert set(pilots) == perimeter
    assert not set(pilots) & center_only
    assert len(pilots) == stats["pilot_nodes_with_translations"]
    assert len(center_only) == stats["quad9_center_only_nodes_excluded"]

    for group in ("REF_A", "REF_B", "MID_WEB"):
        assert len(groups[group]) == 1
        assert groups[group][0] in perimeter, (
            f"{group} is a QUAD9 center with no translational DOFs"
        )
    assert len(groups["PILOT_NODES"]) > 0
    assert len(coords) == len(perimeter | center_only)
    return {
        "target_size_m": target_size,
        "physical_end_plates": physical_end_plates,
        "QUAD9": len(elements),
        "total_nodes": len(coords),
        "pilot_nodes": len(pilots),
        "excluded_center_only_nodes": len(center_only),
    }


def main() -> None:
    p = json.loads((ROOT / "parameters.json").read_text(encoding="utf-8"))
    for h in p["mesh"]["element_sizes_m"]:
        for with_caps in (True, False):
            stats = check_one(p, float(h), with_caps)
            print(
                "OK target={target_size_m:g} m, end_plates={physical_end_plates}: "
                "{QUAD9} QUAD9, {total_nodes} nodes, {pilot_nodes} pilot DOFs "
                "and {excluded_center_only_nodes} excluded centers".format(**stats)
            )


if __name__ == "__main__":
    main()
