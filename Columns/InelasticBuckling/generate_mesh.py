# -*- coding: utf-8 -*-
"""Minimal conforming QUAD9 I-section mesh for the COQUE_3D column.

The top flange, web and bottom flange share nodes at their intersections.
Fillets are intentionally omitted in this three-plate benchmark.
"""
from __future__ import annotations
import math
from pathlib import Path


def generate_mesh(path: Path, length_m: float, section: dict, mesh: dict,
                  end_extension_fraction: float=0.0,
                  end_plate_thickness_m: float=0.0) -> dict:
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
    if not math.isfinite(end_extension_fraction) or not 0.<=end_extension_fraction<0.5:
        raise ValueError("end_extension_fraction debe estar entre 0 y 0.5")
    if not math.isfinite(end_plate_thickness_m) or end_plate_thickness_m<0.:
        raise ValueError("end_plate_thickness_m debe ser no negativo y finito")

    # Las secciones originales x=0 y x=L son nodales y siguen recibiendo
    # cargas y apoyos; los tramos auxiliares quedan fuera de esas secciones.
    # La division central nx no se modifica. Los elementos agregados
    # tienen una longitud no mayor que la de los elementos centrales.
    extension_length=length_m*end_extension_fraction
    n_extension=(max(1,math.ceil(nx*end_extension_fraction))
                 if end_extension_fraction>0. else 0)
    x_vertices=(
        [-extension_length+extension_length*i/n_extension
         for i in range(n_extension)] if n_extension else []
    )
    x_vertices.extend(length_m*i/nx for i in range(nx+1))
    if n_extension:
        x_vertices.extend(
            length_m+extension_length*i/n_extension
            for i in range(1,n_extension+1)
        )
    if n_extension:
        x_nodes=[x_vertices[0]]
        for x_left,x_right in zip(x_vertices,x_vertices[1:]):
            x_nodes.extend(((x_left+x_right)/2.,x_right))
    else:
        # Misma discretizacion numerica exacta del ensayo de torsion.
        x_nodes=[length_m*i/(2*nx) for i in range(2*nx+1)]
    axial_elements_total=len(x_vertices)-1
    index_a=2*n_extension
    index_b=2*(n_extension+nx)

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
            x = x_nodes[i]
            if orientation:
                return node(x,-b/2+b*j/(2*transverse_count),orientation*zf)
            return node(x,0.0,-zf+2*zf*j/(2*transverse_count))

        for j in range(2*transverse_count+1):
            end_a.add(grid(index_a,j))
            end_b.add(grid(index_b,j))
        for j in range(transverse_count):
            for i in range(axial_elements_total):
                a,c = 2*i,2*j
                conn = [
                    grid(a,c),grid(a+2,c),grid(a+2,c+2),grid(a,c+2),
                    grid(a+1,c),grid(a+2,c+1),grid(a+1,c+2),
                    grid(a,c+1),grid(a+1,c+1)]
                elements[f"Q{len(elements)+1}"]=(group,conn)

    # Chapas transversales de cierre soldadas a alas y alma en A y B.
    # Una superficie QUAD9 por cada extremo, en el plano YZ.
    # La cuadricula es conforme: misma discretizacion en Y que las alas
    # y en Z que el alma. Todos los nodos de interseccion son compartidos,
    # sin ecuaciones de diafragma ni contactos adicionales.
    # El espesor se asigna despues mediante AFFE_CARA_ELEM/COQUE.
    end_plate_elements_each_end=ny*nz if end_plate_thickness_m>0. else 0
    if end_plate_elements_each_end:
        for side,x in (("A",0.0),("B",length_m)):
            cap_group="END_PLATE_"+side
            cap_nodes=set()

            def cap_grid(i,j):
                cap_n=node(x,
                           -b/2+b*i/(2*ny),
                           -zf+2*zf*j/(2*nz))
                cap_nodes.add(cap_n)
                return cap_n

            for j in range(nz):
                for i in range(ny):
                    a,c=2*i,2*j
                    conn=[
                        cap_grid(a,c),cap_grid(a+2,c),
                        cap_grid(a+2,c+2),cap_grid(a,c+2),
                        cap_grid(a+1,c),cap_grid(a+2,c+1),
                        cap_grid(a+1,c+2),cap_grid(a,c+1),
                        cap_grid(a+1,c+1)]
                    elements[f"Q{len(elements)+1}"]=(cap_group,conn)
            (end_a if side=="A" else end_b).update(cap_nodes)

    ref_a=node(0,0,0)
    ref_b=node(length_m,0,0)
    ref_m=node(length_m/2,0,0)
    mid_nodes={name for name,x,y,z in coords
               if abs(x-length_m/2)<1.e-10*length_m}
    if ref_a not in end_a or ref_b not in end_b:
        raise RuntimeError("No active centroidal web reference nodes at the ends")
    if ref_m not in mid_nodes:
        raise RuntimeError("El nodo central de x=L/2 debe pertenecer a la malla")
    if len(mid_nodes)!=2*(2*ny+1)+(2*nz+1)-2:
        raise RuntimeError("Seccion central incompleta en x=L/2")

    # Lineas SEG3 en las secciones originales x=0 y x=L.
    # Si hay extensiones, son aristas internas de elementos QUAD9.
    # Las cargas NO se trasladan a los extremos de los tramos auxiliares.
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

    surface_groups=["FLANGE_TOP","WEB","FLANGE_BOTTOM"]
    if end_plate_elements_each_end:
        surface_groups.extend(("END_PLATE_A","END_PLATE_B"))
    groups_ma={group:[eid for eid,(part,_) in elements.items() if part==group]
               for group in surface_groups}
    groups_ma["SHELL"]=list(elements)
    groups_ma.update(edge_groups)
    groups_no={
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
        "extension_elements_each_end":n_extension,
        "end_extension_fraction_each_end":end_extension_fraction,
        "extension_length_m":extension_length,
        "end_plate_thickness_m":end_plate_thickness_m,
        "end_plate_elements_each_end":end_plate_elements_each_end,
        "mesh_x_min_m":-extension_length,
        "mesh_x_max_m":length_m+extension_length,
        "load_support_sections_x_m":[0.,length_m],
        "flange_width_elements":ny,
        "web_height_elements":nz,"end_a_nodes":len(end_a),
        "end_b_nodes":len(end_b),"mid_section_nodes":len(mid_nodes),
        "ref_a":ref_a,"ref_b":ref_b,"ref_m":ref_m,
        "topology":"Three connected QUAD9 midsurfaces; shared interface nodes",
        "sections":sections,
        "note":"LA/LBA: chapas transversales QUAD9 de cierre en x=0 y L, unidas mediante nodos compartidos a alas y alma; sin prolongaciones. Ensayo de torsion sin chapas adicionales."}
