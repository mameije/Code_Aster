#!/usr/bin/env python3
"""Generate a straight SEG2 column mesh in Code_Aster ASCII format.

The column lies on global X, from X=0 to X=L, with local Y parallel
to global Y. Length and nominal element size are expressed in metres.
This routine never invokes Code_Aster and has no external dependencies.
"""
from __future__ import annotations

import math
from pathlib import Path


def generate_mesh(destination: Path, length_m: float, nominal_size_m: float) -> dict:
    """Write a conforming SEG2 mesh and end-node groups."""
    if not all(math.isfinite(v) and v > 0.0 for v in (length_m, nominal_size_m)):
        raise ValueError("Length and element size must be finite and positive")
    count = max(2, int(math.floor(length_m / nominal_size_m + 0.5)))
    actual_size = length_m / count
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="ascii", newline="\n") as output:
        output.write("TITRE\n SHANLEY COLUMN SEG2\nFINSF\nCOOR_3D\n")
        for i in range(count + 1):
            output.write(f"N{i+1} {i * actual_size:.15g} 0. 0.\n")
        output.write("FINSF\nSEG2\n")
        for i in range(count):
            output.write(f"E{i+1} N{i+1} N{i+2}\n")
        output.write("FINSF\nGROUP_MA NOM=COLUMN\n")
        for start in range(1, count + 1, 8):
            output.write(" " + " ".join(
                f"E{i}" for i in range(start, min(start + 8, count + 1))
            ) + "\n")
        output.write("FINSF\nGROUP_NO NOM=END_A\n N1\nFINSF\n")
        output.write(f"GROUP_NO NOM=END_B\n N{count+1}\nFINSF\nFIN\n")
    return {
        "num_elements": count,
        "num_nodes": count + 1,
        "nominal_size_m": nominal_size_m,
        "actual_size_m": actual_size,
        "length_m": length_m,
        "group_ma": "COLUMN",
        "end_a": "END_A",
        "end_b": "END_B",
        "orientation": "beam axis global X; local Y global Y",
    }
