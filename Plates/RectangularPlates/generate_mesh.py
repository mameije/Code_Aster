"""Structured XY plate, normal +Z. All dimensions in metres."""
from pathlib import Path

EDGES = ("x_min", "x_max", "y_min", "y_max")


def divisions(p, index):
    g = p["geometry"]
    n = p["mesh"]["elements_short_side"][index - 1]
    a, b = g["a_m"], g["b_m"]
    # Multiples of four keep the same monitoring points on every mesh.
    return tuple(4 * round(n * side / min(a, b) / 4) for side in (a, b))


def generate_mesh(path: Path, p, index):
    nx, ny = divisions(p, index)
    g = p["geometry"]
    a, b = g["a_m"], g["b_m"]
    # Half-element grid. Odd/odd indices are rotation-only QUAD9 centres.
    X, Y = 2*nx, 2*ny

    def node(i, j):
        return f"N{1+i+j*(X+1)}"

    points = [(node(i, j), a*i/X, b*j/Y) for j in range(Y+1) for i in range(X+1)]
    quads = []
    for j in range(0, Y, 2):
        for i in range(0, X, 2):
            quads.append([node(i+u, j+v) for u, v in (
                (0,0), (2,0), (2,2), (0,2), (1,0), (2,1), (1,2), (0,1), (1,1))])

    # Walk counterclockwise. Each SEG3 shares its three nodes with a QUAD9.
    sides = {
        "x_min": [node(0, j) for j in reversed(range(Y+1))],
        "x_max": [node(X, j) for j in range(Y+1)],
        "y_min": [node(i, 0) for i in range(X+1)],
        "y_max": [node(i, Y) for i in reversed(range(X+1))],
    }
    segments = []
    cells = {"SHELL": [f"Q{i+1}" for i in range(len(quads))]}
    groups = {"A_PIN": [node(0, 0)], "B_ROLL": [node(X, 0)],
              "C_TOP": [node(X, Y)], "D_TOP": [node(0, Y)],
              "CENTRE": [node(nx, ny)], "QUARTER": [node(nx//2, ny)],
              "TRANSL": [node(i, j) for j in range(Y+1) for i in range(X+1)
                         if i%2 == 0 or j%2 == 0],
              "PILOT_NODES": [node(i, j) for j in range(0, Y+1, Y//4)
                              for i in range(0, X+1, X//4)],
              "INTERIOR": [node(i, j) for j in (ny//2, ny, 3*ny//2)
                           for i in (nx//2, nx, 3*nx//2)]}
    # Collect each restrained DOF only once, even at shared corners.
    fixed = {"DZ": set(), "DRX": set(), "DRY": set()}
    for edge, line in sides.items():
        label = edge.upper()
        groups[label] = line
        cells[label] = []
        for k in range(0, len(line)-1, 2):
            name = f"S{len(segments)+1}"
            segments.append((name, line[k], line[k+2], line[k+1]))
            cells[label].append(name)
        bc = p["boundary_conditions"][edge]
        if bc != "F":
            fixed["DZ"].update(line)
        if bc == "C" or (bc == "S" and edge.startswith("x")):
            fixed["DRX"].update(line)
        if bc == "C" or (bc == "S" and edge.startswith("y")):
            fixed["DRY"].update(line)
    for dof, names in fixed.items():
        if names:
            groups["FIX_"+dof] = sorted(names, key=lambda n: int(n[1:]))

    with path.open("w", encoding="ascii", newline="\n") as out:
        out.write("TITRE\n Rectangular plate COQUE_3D\nFINSF\nCOOR_3D\n")
        for name, x, y in points:
            out.write(f"{name} {x:.15g} {y:.15g} 0.\n")
        out.write("FINSF\nQUAD9\n")
        for name, q in zip(cells["SHELL"], quads):
            out.write(name + " " + " ".join(q[:4]) + "\n " + " ".join(q[4:]) + "\n")
        out.write("FINSF\nSEG3\n")
        for segment in segments:
            out.write(" ".join(segment) + "\n")
        out.write("FINSF\n")
        for kind, data in (("GROUP_MA", cells), ("GROUP_NO", groups)):
            for name, members in data.items():
                out.write(f"{kind} NOM={name}\n")
                for k in range(0, len(members), 8):
                    out.write(" " + " ".join(members[k:k+8]) + "\n")
                out.write("FINSF\n")
        out.write("FIN\n")

    n = len(points)
    return dict(nx=nx, ny=ny, num_quad9=nx*ny, num_seg3=len(segments), num_nodes=n,
                shell_dofs=6*n-3*nx*ny, fixed_dofs=[k for k,v in fixed.items() if v])
