#!/usr/bin/env python3
"""Prepare and run the HEB 200 POU_D_EM elastic verification cases.

Three independent, small-load checks: axial shortening and terminal
rotation under an end moment about each principal axis. Each mesh density and cross-section fiber density is independently configurable.
Code_Aster is needed only for solver runs.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
import subprocess
from pathlib import Path

from fiber_section import export_fibers, fiber_properties, make_fibers, validate_properties
from generate_mesh import generate_mesh

ROOT = Path(__file__).resolve().parent
TESTS = ('axial', 'bending_y', 'bending_z')


def prepare_fiber(data: dict, length_m: float, index: int) -> tuple[Path, dict]:
    """Create isolated job folders and explicit numerical references."""
    section = data['section']
    spec = data['fiber_section']
    settings = data['fiber_elastic']
    e = float(data['material']['E_MN_m2'])
    points = make_fibers(spec)
    props = fiber_properties(points)
    errors = validate_properties(spec, section, props)
    root = ROOT / 'results' / 'fiber' / f'M{index:02d}'
    if root.is_symlink():
        raise ValueError('Refusing to replace a symlinked result directory')
    if root.exists():
        shutil.rmtree(root)
    root.mkdir(parents=True)
    export_fibers(points, root/'section_fibers.csv')
    (root/'section_properties.json').write_text(json.dumps({
        'integration': props, 'relative_errors': errors, 'tabulated': section,
        'comment': 'Gauss-fiber reference; no Code_Aster solution has been performed',
    }, indent=2)+'\n', encoding='utf-8')
    elements = data['mesh_element_counts'][index-1]
    size = length_m / elements
    parameters_sha = hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()
    p_axial = settings['axial_force_MN']
    m_bend = settings['end_moment_MNm']
    # For a simply supported beam with one end couple, theta(L)=ML/(3EI).
    tests = {
        'axial': ('DX', -p_axial, p_axial*length_m/(e*props['area_m2'])),
        'bending_y': ('DRY', +m_bend, m_bend*length_m/(3*e*props['Iy_m4'])),
        'bending_z': ('DRZ', +m_bend, m_bend*length_m/(3*e*props['Iz_m4'])),
    }
    for test_id, (measured_dof, signed_load, reference_abs) in tests.items():
        folder = root/test_id
        folder.mkdir()
        mesh_data = generate_mesh(folder/'column.mail', length_m, size)
        if mesh_data['num_elements'] != elements:
            raise RuntimeError('Unexpected mesh element count')
        (folder/'mesh.json').write_text(json.dumps(mesh_data,indent=2)+'\n',encoding='utf-8')
        case = {
            'units': data['units'], 'material': 'elastic', 'load_case': test_id,
            'measured_dof': measured_dof, 'load': signed_load,
            'reference_abs': reference_abs, 'E_MN_m2': e,
            'nu': data['material']['nu'], 'A_m2': section['area_m2'],
            'Iy_m4': section['Iy_m4'], 'Iz_m4': section['Iz_m4'],
            'Jx_m4': section['Jx_m4'], 'relative_area_tolerance': spec['relative_area_tolerance'],
            'relative_inertia_tolerance': spec['relative_inertia_tolerance'],
            'parameters_sha256': parameters_sha, 'mesh_index': index,
        }
        (folder/'case.json').write_text(json.dumps(case,indent=2)+'\n',encoding='utf-8')
        (folder/'fiber_points.json').write_text(json.dumps(points)+'\n',encoding='utf-8')
        stem = 'Column_Fiber_Elastic'
        shutil.copy2(ROOT/(stem+'.comm'),folder/(stem+'.comm'))
        resources = data['solver_resources']
        export = (
            f"P time_limit {resources['time_limit_s']}\n"
            f"P memory_limit {resources['memory_limit_MB']}\n"
            f"P ncpus {resources['ncpus']}\n"
            f"P mpi_nbcpu {resources['mpi_nbcpu']}\n"
            f"F comm {stem}.comm D 1\n"
            f"F mess {stem}.mess R 6\n"
            f"F rmed {stem}.med R 80\n"
        )
        (folder/(stem+'.export')).write_text(export,encoding='utf-8')
        print(f'PREPARED FIBER: M{index:02d} {test_id} | '
              f'{mesh_data["num_elements"]} SEG2 | {len(points)} fibers',flush=True)
    return root, props


def execute_fiber(root: Path, aster: str) -> None:
    executable = shutil.which(aster) or (aster if Path(aster).is_file() else None)
    if executable is None:
        raise FileNotFoundError(f'Code_Aster launcher not found: {aster}')
    for test_id in TESTS:
        folder = root/test_id
        stem = 'Column_Fiber_Elastic'
        logfile = folder/(stem+'.log')
        with logfile.open('w',encoding='utf-8') as stream:
            status = subprocess.run([executable,stem+'.export'],cwd=folder,
                                    stdout=stream,stderr=subprocess.STDOUT,check=False).returncode
        if status:
            raise RuntimeError(f'Fiber case {test_id} exited with {status}; inspect {logfile}')
        if not (folder/(stem+'_results.csv')).is_file():
            raise RuntimeError(f'Missing numerical fiber results for {test_id}')
        print(f'FIBER SOLVED: {folder}',flush=True)
    report = root/'validation.csv'
    rows = []
    for test_id in TESTS:
        with (root/test_id/'Column_Fiber_Elastic_results.csv').open(
            newline='',encoding='utf-8') as stream:
            rows.extend(csv.DictReader(stream))
    with report.open('w',newline='',encoding='utf-8') as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f'FIBER VALIDATION: {report}',flush=True)
    for row in rows:
        print(f"  {row['load_case']}: observed={row['measured_abs']}; "
              f"reference={row['reference_abs']}; difference={row['relative_error_pct']} %")


def run_fiber(data: dict, index: int | None, prepare_only: bool, aster: str,
              length_m: float) -> None:
    settings = data.get('fiber_elastic', {})
    for key in ('axial_force_MN','end_moment_MNm'):
        value = settings.get(key)
        if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value) or value<=0:
            raise ValueError(f'Invalid positive fiber_elastic.{key}')
    indices = range(1,len(data['mesh_element_counts'])+1) if index is None else (index,)
    if not prepare_only and not (shutil.which(aster) or Path(aster).is_file()):
        raise FileNotFoundError(f'Code_Aster launcher not found: {aster}')
    for mesh_index in indices:
        root,_ = prepare_fiber(data,length_m,mesh_index)
        if not prepare_only:
            execute_fiber(root,aster)
