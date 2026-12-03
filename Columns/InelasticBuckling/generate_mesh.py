# -*- coding: utf-8 -*-
"""Minimal conforming QUAD9 I-section mesh for the COQUE_3D column.

The top flange, web and bottom flange share nodes at their intersections.
Fillets are intentionally omitted in this three-plate benchmark.
"""
from __future__ import annotations
import math
from pathlib import Path


def generate_mesh(path: Path, length_m: float, section: dict, mesh: dict) -> dict:
    b = float(section["width_m"])
    h = float(section["height_m"])
    tf = float(section["flange_thickness_m"])
    tw = float(section["web_thickness_m"])
    nx, ny, nz = (mesh[k] for k in (
        "axial_elements", "flange_width_elements", "web_height_elements"))
    if not all(math.isfinite(v) and v > 0 for v in (b, h, tf, tw, length_m)):
        raise ValueError("Invalid section dimensions or column length")
    if 2*tf >= h or tw >= b:
        raise ValueError("Invalid plate thicknesses")
    if any(type(n) is not int or n < 2 for n in (nx,ny,nz)):
        raise ValueError("All QUAD9 element counts must be integers >= 2")
    zf = (h-tf)/2

    # Shared coordinate lookup makes the web-to-flange connection conforming.
    nodes = {}
    coords = []
    def node(x,y,z):
        key = tuple(round(float(v),12) for v in (x,y,z))
        if key not in nodes:
            nodes[key] = f"N{len(nodes)+1}"
            coords.append((nodes[key],*key))
        return nodes[key]

    elements = {}
    end_a, end_b = set(), set()
    for group, transverse_count, orientation in (
        ("FLANGE_TOP",ny,1),("WEB",nz,0),("FLANGE_BOTTOM",ny,-1)):
        def grid(i,j):
            x = length_m*i/(2*nx)
            if orientation:
                return node(x,-b/2+b*j/(2*transverse_count),orientation*zf)
            return node(x,0.0,-zf+2*zf*j/(2*transverse_count))

        for j in range(2*transverse_count+1):
            end_a.add(grid(0,j))
            end_b.add(grid(2*nx,j))
        for j in range(transverse_count):
            for i in range(nx):
                a,c = 2*i,2*j
                conn = [
                    grid(a,c),grid(a+2,c),grid(a+2,c+2),grid(a,c+2),
                    grid(a+1,c),grid(a+2,c+1),grid(a+1,c+2),
                    grid(a,c+1),grid(a+1,c+1)]
                elements[f"Q{len(elements)+1}"]=(group,conn)

    ref_a=node(0,0,0)
    ref_b=node(length_m,0,0)
    if ref_a not in end_a or ref_b not in end_b:
        raise RuntimeError("No active centroidal web reference nodes at the ends")

    # Pesos de area de cada borde para el acoplamiento axial medio.
    # Cuadratura de Simpson en las lineas de alas y alma: sin duplicar
    # los nodos compartidos en las uniones.
    coords_by_name={name:(x,y,z) for name,x,y,z in coords}
    end_sections={}
    for end_name,x_ref,ref in (("A",0.0,ref_a),("B",length_m,ref_b)):
        tributary={}
        for kind,parts,thickness in (
            ("flange_top",ny,tf),("web",nz,tw),("flange_bottom",ny,tf)):
            step=(b if kind!="web" else 2*zf)/parts
            for j in range(2*parts+1):
                if kind=="web":
                    y,z=0.0,-zf+2*zf*j/(2*parts)
                else:
                    y=-b/2+b*j/(2*parts)
                    z=zf if kind=="flange_top" else -zf
                name=node(x_ref,y,z)
                coef=1 if j in (0,2*parts) else (4 if j%2 else 2)
                tributary[name]=tributary.get(name,0.0)+thickness*step*coef/6
        total=math.fsum(tributary.values())
        target=2*b*tf+2*zf*tw
        if abs(total-target)>1e-12*target:
            raise RuntimeError("La ponderacion de area de extremo no coincide con la seccion")
        if set(tributary)!=(end_a if end_name=="A" else end_b):
            raise RuntimeError("Inconsistencia de nodos en el borde extremo")
        end_sections[end_name]={
            "reference_node":ref,
            "nodes":[{
                "name":name,
                "y_m":coords_by_name[name][1],
                "z_m":coords_by_name[name][2],
                "weight":tributary[name]/total
            } for name in sorted(tributary,key=lambda n:int(n[1:]))],
        }

    groups_ma={group:[eid for eid,(part,_) in elements.items() if part==group]
               for group in ("FLANGE_TOP","WEB","FLANGE_BOTTOM")}
    groups_ma["SHELL"]=list(elements)
    groups_no={
        "END_A":sorted(end_a,key=lambda s:int(s[1:])),
        "END_B":sorted(end_b,key=lambda s:int(s[1:])),
        "REF_A":[ref_a],"REF_B":[ref_b]}
    def group_write(stream,keyword,name,ids):
        stream.write(f"{keyword} NOM={name}\n")
        for i in range(0,len(ids),8):
            stream.write(" "+" ".join(ids[i:i+8])+"\n")
        stream.write("FINSF\n")

    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("w",encoding="ascii",newline="\n") as out:
        out.write("TITRE\n HEB 200 COQUE3D QUAD9\nFINSF\nCOOR_3D\n")
        for name,x,y,z in coords:
            out.write(f"{name} {x:.15g} {y:.15g} {z:.15g}\n")
        out.write("FINSF\nQUAD9\n")
        for eid,(_,conn) in elements.items():
            out.write(f"{eid} "+" ".join(conn[:4])+"\n "+" ".join(conn[4:])+"\n")
        out.write("FINSF\n")
        for name,ids in groups_ma.items():
            group_write(out,"GROUP_MA",name,ids)
        for name,ids in groups_no.items():
            group_write(out,"GROUP_NO",name,ids)
        out.write("FIN\n")
    return {
        "num_elements":len(elements),"num_nodes":len(nodes),
        "axial_elements":nx,"flange_width_elements":ny,
        "web_height_elements":nz,"end_a_nodes":len(end_a),
        "end_b_nodes":len(end_b),"ref_a":ref_a,"ref_b":ref_b,
        "topology":"Three connected QUAD9 midsurfaces; shared interface nodes",
        "end_sections":end_sections,
        "note":"End sections are rigid in plane; axial warping is configurable"}
