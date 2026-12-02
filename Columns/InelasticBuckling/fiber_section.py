#!/usr/bin/env python3
"""Parametric Gauss integration of the archived HEB 200 fiber geometry.

Reproduces the flange/web/inner-fillet construction in Columna1.comm.
The four inner fillets are discretized into radial bands with 4-point
Gauss integration, and two points across their varying width.
No Code_Aster import and no third-party dependencies are required.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

_GAUSS = {
    2: ((-0.5773502691896257645, 1.0),
        (+0.5773502691896257645, 1.0)),
    4: ((-0.8611363115940525752, 0.3478548451374538574),
        (-0.3399810435848562648, 0.6521451548625461426),
        (+0.3399810435848562648, 0.6521451548625461426),
        (+0.8611363115940525752, 0.3478548451374538574)),
}


def gauss_interval(a: float, b: float, order: int):
    """Return exact Gauss-Legendre abscissae and integration weights."""
    middle, half = (a + b)/2, (b - a)/2
    for xi, weight in _GAUSS[order]:
        yield middle + half*xi, half*weight


def rectangle_fibers(y0, y1, z0, z1, ny, nz):
    """Two-point quadrature per direction in every rectangle."""
    for i in range(ny):
        ya = y0 + (y1-y0)*i/ny
        yb = y0 + (y1-y0)*(i+1)/ny
        for j in range(nz):
            za = z0 + (z1-z0)*j/nz
            zb = z0 + (z1-z0)*(j+1)/nz
            for y, wy in gauss_interval(ya, yb, 2):
                for z, wz in gauss_interval(za, zb, 2):
                    yield (y, z, wy*wz)


def make_fibers(p: dict) -> tuple[tuple[float, float, float], ...]:
    """HEB 200 fibers: 2 flanges, web and four interior root fillets."""
    b, h = p['width_m'], p['height_m']
    tf, tw, r = p['flange_thickness_m'], p['web_thickness_m'], p['root_radius_m']
    nwidth = p['flange_width_subdivisions']
    ntf = p['flange_thickness_subdivisions']
    nweb = p['web_height_subdivisions']
    nfillet = p['fillet_bands']
    for name, value in [('width', b), ('height', h), ('flange', tf), ('web', tw), ('radius', r)]:
        if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value) or value <= 0:
            raise ValueError(f'Invalid fiber-section dimension: {name}')
    for key in ('flange_width_subdivisions', 'flange_thickness_subdivisions',
                'web_height_subdivisions', 'fillet_bands'):
        if type(p[key]) is not int or p[key] <= 0:
            raise ValueError(f'{key} must be a positive integer')
    if tw >= b or 2*tf >= h or r > (b-tw)/2 or r > (h-2*tf)/2:
        raise ValueError('The fiber-section dimensions overlap or are inconsistent')
    yout, zout = b/2, h/2
    zweb = zout - tf
    yweb = tw/2
    points = []
    points.extend(rectangle_fibers(-yout, yout, zweb, zout, nwidth, ntf))
    points.extend(rectangle_fibers(-yout, yout, -zout, -zweb, nwidth, ntf))
    points.extend(rectangle_fibers(-yweb, yweb, -zweb, zweb, 2, nweb))
    for sign_z in (-1, 1):
        for sign_y in (-1, 1):
            for j in range(nfillet):
                sa, sb = r*j/nfillet, r*(j+1)/nfillet
                for s, ws in gauss_interval(sa, sb, 4):
                    width = r - math.sqrt(max(0, r*r-s*s))
                    z = sign_z*(zweb-r+s)
                    for eta, wy in gauss_interval(0, width, 2):
                        y = sign_y*(yweb+eta)
                        points.append((y, z, wy*ws))
    return tuple(points)


def fiber_properties(points: tuple) -> dict:
    """Numerically integrated area, inertia and first moments."""
    return {
        'num_fibers': len(points),
        'area_m2': math.fsum(a for _, _, a in points),
        'Iy_m4': math.fsum(a*z*z for _, z, a in points),
        'Iz_m4': math.fsum(a*y*y for y, _, a in points),
        'Sy_m3': math.fsum(a*y for y, _, a in points),
        'Sz_m3': math.fsum(a*z for _, z, a in points),
    }


def validate_properties(p: dict, section: dict, properties: dict) -> dict:
    """Verify quadrature against the tabulated, independently supplied section."""
    error = {}
    for name, tolerance in (('area_m2', p['relative_area_tolerance']),
                            ('Iy_m4', p['relative_inertia_tolerance']),
                            ('Iz_m4', p['relative_inertia_tolerance'])):
        if not 0 < tolerance < 1:
            raise ValueError('Invalid relative section tolerance')
        error[name+'_relative_error'] = properties[name]/section[name] - 1.0
        if abs(error[name+'_relative_error']) > tolerance:
            raise ValueError(f'Incompatible fiber and tabulated section: {name}')
    if abs(properties['Sy_m3']) > 1e-10 or abs(properties['Sz_m3']) > 1e-10:
        raise ValueError('Integrated section centroid is not at the origin')
    return error


def export_fibers(points: tuple, destination: Path) -> None:
    """Export each integration point for subsequent ParaView visualization."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream)
        writer.writerow(('fiber_id', 'local_y_m', 'local_z_m', 'area_m2'))
        for i, (y, z, a) in enumerate(points, 1):
            writer.writerow((i, y, z, a))
