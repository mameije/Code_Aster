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
    if nx%2:
        raise ValueError("axial_elements debe ser par para tener una seccion en x=L/2")
    # Discretizacion longitudinal uniforme, entre las secciones A y B.
    # Sin tramos auxiliares ni placas transversales en los extremos.
    x_nodes=[length_m*i/(2*nx) for i in range(2*nx+1)]
    axial_elements_total=nx
    index_a=0
    index_b=2*nx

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
    flange_a_nodes, flange_b_nodes = set(), set()
    web_a_nodes, web_b_nodes = set(), set()
    for group, transverse_count, orientation in (
        ("FLANGE_TOP",ny,1),("WEB",nz,0),("FLANGE_BOTTOM",ny,-1)):
        def grid(i,j):
            x = x_nodes[i]
            if orientation:
                return node(x,-b/2+b*j/(2*transverse_count),orientation*zf)
            return node(x,0.0,-zf+2*zf*j/(2*transverse_count))

        for j in range(2*transverse_count+1):
            n_a=grid(index_a,j)
            n_b=grid(index_b,j)
            end_a.add(n_a)
            end_b.add(n_b)
            if orientation:
                # Bordes transversales de ambas alas en A y B.
                # Incluye vertices y nodos intermedios de QUAD9.
                flange_a_nodes.add(n_a)
                flange_b_nodes.add(n_b)
            else:
                # Borde transversal del alma en A y B.
                web_a_nodes.add(n_a)
                web_b_nodes.add(n_b)
        for j in range(transverse_count):
            for i in range(axial_elements_total):
                a,c = 2*i,2*j
                conn = [
                    grid(a,c),grid(a+2,c),grid(a+2,c+2),grid(a,c+2),
                    grid(a+1,c),grid(a+2,c+1),grid(a+1,c+2),
                    grid(a,c+1),grid(a+1,c+1)]
                elements[f"Q{len(elements)+1}"]=(group,conn)

    ref_a=node(0,0,0)
    ref_b=node(length_m,0,0)
    ref_m=node(length_m/2,0,0)
    # REF_A/REF_B ya reciben DY=0 individualmente. Excluirlos de
    # WEB_A/WEB_B evita imponer una misma DDL dos veces.
    web_a_nodes.discard(ref_a)
    web_b_nodes.discard(ref_b)
    if len(flange_a_nodes)!=2*(2*ny+1) or len(flange_b_nodes)!=2*(2*ny+1):
        raise RuntimeError("Grupos nodales de alas en A/B incompletos")
    if len(web_a_nodes)!=2*nz or len(web_b_nodes)!=2*nz:
        raise RuntimeError("Grupos nodales de alma en A/B incompletos")
    mid_nodes={name for name,x,y,z in coords
               if abs(x-length_m/2)<1.e-10*length_m}
    if ref_a not in end_a or ref_b not in end_b:
        raise RuntimeError("No active centroidal web reference nodes at the ends")
    if ref_m not in mid_nodes:
        raise RuntimeError("El nodo central de x=L/2 debe pertenecer a la malla")
    if len(mid_nodes)!=2*(2*ny+1)+(2*nz+1)-2:
        raise RuntimeError("Seccion central incompleta en x=L/2")

    # Las lineas SEG3 de compresion coinciden con los bordes
    # fisicos de alas y alma de las secciones A (x=0) y B (x=L).
    segments={}
    edge_groups={}
    for side,x in (("A",0.0),("B",length_m)):
        for prefix,npart in (("ALA_SUP",ny),("ALMA",nz),("ALA_INF",ny)):
            group_name=f"{prefix}_{side}"
            edge_groups[group_name]=[]
            def boundary_node(j):
                if prefix=="ALMA":
                    return node(x,0.0,-zf+2*zf*j/(2*npart))
                y=-b/2+b*j/(2*npart)
                return node(x,y,zf if prefix=="ALA_SUP" else -zf)
            for j in range(npart):
                a=boundary_node(2*j)
                b_end=boundary_node(2*j+2)
                mid=boundary_node(2*j+1)
                name=f"S{len(segments)+1}"
                segments[name]=(a,b_end,mid)
                edge_groups[group_name].append(name)

    coords_by_name={name:(x,y,z) for name,x,y,z in coords}
    sections={}
    for side,ref,node_set in (("A",ref_a,end_a),("B",ref_b,end_b),
                              ("M",ref_m,mid_nodes)):
        sections[side]={
            "reference_node":ref,
            "nodes":[{"name":name,
                      "y_m":coords_by_name[name][1],
                      "z_m":coords_by_name[name][2]}
                     for name in sorted(node_set,key=lambda n:int(n[1:]))]
        }

    groups_ma={group:[eid for eid,(part,_) in elements.items() if part==group]
               for group in ("FLANGE_TOP","WEB","FLANGE_BOTTOM")}
    groups_ma["SHELL"]=list(elements)
    groups_ma.update(edge_groups)
    groups_no={
        "FLANGES_A":sorted(flange_a_nodes,key=lambda s:int(s[1:])),
        "WEB_A":sorted(web_a_nodes,key=lambda s:int(s[1:])),
        "FLANGES_B":sorted(flange_b_nodes,key=lambda s:int(s[1:])),
        "WEB_B":sorted(web_b_nodes,key=lambda s:int(s[1:])),
        "END_A":sorted(end_a,key=lambda s:int(s[1:])),
        "END_B":sorted(end_b,key=lambda s:int(s[1:])),
        "MID_SECTION":sorted(mid_nodes,key=lambda s:int(s[1:])),
        "REF_A":[ref_a],"REF_B":[ref_b],"REF_M":[ref_m]}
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
        out.write("FINSF\nSEG3\n")
        for eid,conn in segments.items():
            out.write(f"{eid} "+" ".join(conn)+"\n")
        out.write("FINSF\n")
        for name,ids in groups_ma.items():
            group_write(out,"GROUP_MA",name,ids)
        for name,ids in groups_no.items():
            group_write(out,"GROUP_NO",name,ids)
        out.write("FIN\n")
    return {
        "num_elements":len(elements),"num_nodes":len(nodes),
        "num_edge_segments":len(segments),
        "edge_groups":{name:len(items) for name,items in edge_groups.items()},
        "axial_elements":nx,"axial_elements_total":axial_elements_total,
        "mesh_x_min_m":0.,
        "mesh_x_max_m":length_m,
        "load_support_sections_x_m":[0.,length_m],
        "flange_width_elements":ny,
        "web_height_elements":nz,
        "flange_a_nodes":len(flange_a_nodes),
        "flange_b_nodes":len(flange_b_nodes),
        "web_a_nodes":len(web_a_nodes),
        "web_b_nodes":len(web_b_nodes),
        "end_a_nodes":len(end_a),
        "end_b_nodes":len(end_b),"mid_section_nodes":len(mid_nodes),
        "ref_a":ref_a,"ref_b":ref_b,"ref_m":ref_m,
        "topology":"Three connected QUAD9 midsurfaces; shared interface nodes",
        "sections":sections,
        "note":"Tres superficies longitudinales COQUE_3D. Grupos FLANGES_A/B: DZ=0; WEB_A/B: DY=0, excluyendo los nodos REF_A y REF_B para evitar duplicidades."}
