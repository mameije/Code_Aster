# -*- coding: utf-8 -*-
"""Extract Newton/MUMPS tangent inertia from a completed Code_Aster run.

Adapted from the C03 Sabir-Lock-Wardle verification workflow. This module
does not modify the solver formulation, stop runs, or estimate eigenvalues.
Only successfully archived nonlinear increments are included.
"""
from __future__ import annotations

import csv
import math
import re
from pathlib import Path

PIVOT_COLUMNS = ("negative_pivots", "lagrange_dofs", "negative_eigenvalues")

# The French Code_Aster 18.1.8 .mess format, as used in Verification C03.
NUMBER = r"[-+]?\d+(?:\.\d*)?(?:[EeDd][-+]?\d+)?"
STEP = re.compile(r"^\s*Instant de calcul:\s*(" + NUMBER + r")", re.M)
ARCHIVE = re.compile(
    r"Champ stocké <DEPL> à l'instant\s+(" + NUMBER +
    r")\s+pour le numéro d'ordre\s+(\d+)")
FACTOR = re.compile(
    r"Nombre de pivots négatifs\s*:\s*(\d+)\s*"
    r"Code arrêt\s*:\s*-?\d+\s*Code retour\s*:\s*(-?\d+)")
LAGRANGE = re.compile(
    r"(\d+)\s+sont les couples de paramètres de Lagrange associés\s+"
    r"aux\s+(\d+)\s+relations linéaires dualisées")


def _real(value: str) -> float:
    return float(value.replace("D", "E").replace("d", "e"))


def read_pivots(mess_path: Path) -> tuple[int, dict[int, tuple[float, int]]]:
    """Return actual Lagrange baseline and inertia at archived state orders.

    The first successful factorization supplies the initial tangent.
    For each converged increment, take the last successful factorization
    preceding its DEPL archive marker. Failed attempts are ignored.
    """
    log = mess_path.read_text(encoding="utf-8", errors="replace")
    found = LAGRANGE.search(log)
    if found is None:
        raise ValueError("Lagrange DOF count not found in " + str(mess_path))
    lagrange, relations = map(int, found.groups())
    if lagrange != 2 * relations:
        raise ValueError("Expected independent double Lagrange constraints")

    steps = list(STEP.finditer(log))
    if not steps:
        raise ValueError("No calculation increments found in " + str(mess_path))
    initial = ARCHIVE.search(log[:steps[0].start()])
    if initial is None or int(initial[2]) != 0:
        raise ValueError("Initial archived order zero is missing")

    states: dict[int, tuple[float, int]] = {}
    for i, step in enumerate(steps):
        end = steps[i + 1].start() if i + 1 < len(steps) else len(log)
        block = log[step.end():end]
        archive = ARCHIVE.search(block)
        if archive is None:
            continue
        if not math.isclose(
            _real(step[1]), _real(archive[1]),
            rel_tol=1.e-10, abs_tol=1.e-12
        ):
            raise ValueError("Calculation/archived instant mismatch")
        factors = FACTOR.findall(block[:archive.start()])
        if not factors or int(factors[-1][1]) != 0:
            raise ValueError(
                f"Missing successful final factorization at order {archive[2]}")
        if i == 0 and int(factors[0][1]) == 0:
            states[0] = (_real(initial[1]), int(factors[0][0]))
        order = int(archive[2])
        if order in states:
            raise ValueError(f"Duplicate archived nonlinear order {order}")
        states[order] = (_real(archive[1]), int(factors[-1][0]))

    if 0 not in states:
        end = steps[1].start() if len(steps) > 1 else len(log)
        first = FACTOR.search(log[steps[0].end():end])
        if first is None or int(first[2]) != 0:
            raise ValueError("No successful initial tangent factorization found")
        states[0] = (_real(initial[1]), int(first[1]))
    return lagrange, states


def add_pivot_columns(folder: Path, stem: str) -> None:
    """Append inertia columns to the CSV after strict time/order matching.

    Existing trajectory data are preserved and are only replaced after
    every recorded converged step has been matched to the solver log.
    """
    folder = Path(folder)
    trajectory = folder / (stem + "_trajectory.csv")
    with trajectory.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        columns = list(reader.fieldnames or ())
        rows = list(reader)
    if not rows or not {"step_order", "pseudo_time"}.issubset(columns):
        raise ValueError("Invalid nonlinear trajectory: " + str(trajectory))
    orders = [int(row["step_order"]) for row in rows]
    if len(orders) != len(set(orders)):
        raise ValueError("Duplicate trajectory step orders")

    lagrange, states = read_pivots(folder / (stem + ".mess"))
    if set(states) != set(orders):
        raise ValueError("Archived states and CSV trajectory orders differ")
    for row, order in zip(rows, orders):
        instant, negative = states[order]
        if not math.isclose(
            float(row["pseudo_time"]), instant,
            rel_tol=1.e-10, abs_tol=1.e-12
        ):
            raise ValueError(f"Pseudo-time mismatch at step {order}")
        if negative < lagrange:
            raise ValueError(
                f"Negative MUMPS count is below Lagrange baseline at {order}")
        row.update(
            negative_pivots=negative,
            lagrange_dofs=lagrange,
            negative_eigenvalues=negative-lagrange,
        )

    columns = [col for col in columns if col not in PIVOT_COLUMNS]
    columns += list(PIVOT_COLUMNS)
    temp = trajectory.with_suffix(".csv.tmp")
    with temp.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(trajectory)
    print(f"PIVOTS: {len(rows)} archived states; "
          f"Lagrange baseline = {lagrange}", flush=True)
