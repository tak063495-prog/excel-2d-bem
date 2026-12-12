"""Read EXSSAS inputs without executing macros or trusting cached results.

Units: m, kN, kPa, degrees. Third-party VBA is never extracted or redistributed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import re

import openpyxl
from shapely.geometry import LineString, Point, Polygon, box
from shapely.ops import polygonize, unary_union


def number(value, cell, *, integer=False, minimum=None):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{cell}: finite numeric input required (formulas are not evaluated)")
    if integer and value != int(value):
        raise ValueError(f"{cell}: integer required")
    if minimum is not None and value < minimum:
        raise ValueError(f"{cell}: value must be >= {minimum}")
    return int(value) if integer else float(value)


def layer_overrides(ground, overrides, *, plastic=False):
    """Normalize an optional sparse JSON map, retaining workbook strength data."""
    if overrides is None:
        return {}
    if not isinstance(overrides, dict):
        raise ValueError('layer_materials must map layer numbers to property dictionaries')
    ids = {str(layer['id']): layer for layer in ground['layers']}
    allowed = {'E', 'nu'} | ({'psi_deg'} if plastic else set())
    out = {}
    for layer, props in overrides.items():
        key = str(layer)
        if (key not in ids or key in out or not isinstance(props, dict) or not props
                or set(props)-allowed):
            raise ValueError(f'Unknown layer or unsupported layer properties: {key}')
        if any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v)
               for v in props.values()):
            raise ValueError('Layer properties must be finite numbers')
        if (props.get('E', 1) <= 0 or not -1 < props.get('nu', 0) < .5
                or not 0 <= props.get('psi_deg', 0) <= ids[key]['phi']):
            raise ValueError(f'Layer {key} requires E > 0, -1 < nu < 0.5 and 0 <= psi <= phi')
        out[key] = dict(props)
    return out


def read_layer_materials(path):
    if path is None:
        return None

    def pairs(entries):
        result = {}
        for key, value in entries:
            if key in result:
                raise ValueError(f'Duplicate layer or property: {key}')
            result[key] = value
        return result

    result = json.loads(path.read_text(encoding='utf-8-sig'), object_pairs_hook=pairs)
    if not isinstance(result, dict):
        raise ValueError('Layer properties must be a JSON object')
    return result


def layer_arguments(parser, *, plastic=False):
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--layer-materials', type=Path, help='JSON map of material number to properties')
    if plastic:
        group.add_argument('--layer', action='append', help='Repeat ID,E,nu,psi_deg with empty defaults')


def layer_settings(args):
    if not getattr(args, 'layer', None):
        return read_layer_materials(args.layer_materials)
    props = {}
    for entry in args.layer:
        parts = entry.split(',')
        if len(parts) != 4 or parts[0] in props:
            raise ValueError('Expected one ID,E,nu,psi_deg per layer')
        props[parts[0]] = {k: float(v) for k, v in zip(('E', 'nu', 'psi_deg'), parts[1:]) if v}
    return props


def read_ground(path):
    """Literal inputs only; formulas/external links cannot supply trusted inputs."""
    path = Path(path)
    before = hashlib.sha256(path.read_bytes()).hexdigest()
    wb = openpyxl.load_workbook(path, read_only=True, data_only=False, keep_links=False)
    source_cells = {}

    def table_count(sheet, col, first, last):
        values = [wb[sheet][f'{col}{r}'].value for r in range(first, last + 1)]
        used = [v is not None and v != '' for v in values]
        count = sum(used)
        if used != [True] * count + [False] * (len(values) - count):
            raise ValueError(f'{sheet}: blank rows inside the input table')
        return count

    # Only these built-in count formulas are accepted, recomputed from literal
    # input tables. Cached formula values (including counts) are never trusted.
    counts = {
        ('POINT', 'E3'): ('=COUNTIF(B5:B124,">=0")', lambda: table_count('POINT', 'B', 5, 124)),
        ('SOIL', 'L2'): ('=MAX(COUNTIF(E6:E25,">=0"),COUNTA(C6:C25))', lambda: table_count('SOIL', 'C', 6, 25)),
        ('LAYOR', 'F2'): ('=COUNTA(D10:D29)', lambda: table_count('LAYOR', 'D', 10, 29)),
        ('LOAD', 'G3'): ('=COUNTIF(E5:E14,">0")', lambda: table_count('LOAD', 'E', 5, 14)),
    }

    def cell(sheet, address):
        value = wb[sheet][address].value
        if isinstance(value, str) and value.startswith('='):
            expected, calculate = counts.get((sheet, address), (None, None))
            if value != expected:
                raise ValueError(f'{sheet}!{address}: formula input requires explicit values')
            source_cells[f'{sheet}!{address}:formula'] = value
            value = calculate()
        source_cells[f'{sheet}!{address}'] = value
        return value

    def num(sheet, address, **kw):
        return number(cell(sheet, address), f'{sheet}!{address}', **kw)

    def ids(sheet, address, points):
        text = cell(sheet, address)
        if not isinstance(text, str) or not re.fullmatch(r'\s*\d+(?:[\s,\-]+\d+)*\s*', text):
            raise ValueError(f'{sheet}!{address}: point ID list required')
        result = [int(v) for v in re.split(r'[\s,\-]+', text.strip())]
        if any(v not in points for v in result):
            raise ValueError(f'{sheet}!{address}: unknown point ID')
        return result

    try:
        count = num('POINT', 'E3', integer=True, minimum=3)
        if count > 120:
            raise ValueError('POINT: exceeds supported EXSSAS point table')
        points = {}
        for row in range(5, 5 + count):
            key = num('POINT', f'B{row}', integer=True, minimum=1)
            if key in points:
                raise ValueError('POINT: duplicate point ID')
            points[key] = [num('POINT', f'C{row}'), num('POINT', f'D{row}')]
        ground_ids = ids('LAYOR', 'D8', points)
        water_ids = ids('LAYOR', 'D9', points)
        ground = [points[k] for k in ground_ids]
        water = [points[k] for k in water_ids]
        if any(b[0] < a[0] for a, b in zip(ground, ground[1:])):
            raise ValueError('Ground must progress left to right; vertical faces are supported')
        if any(b[0] <= a[0] for a, b in zip(water, water[1:])):
            raise ValueError('Water profile X coordinates must strictly increase')
        nlayer = num('SOIL', 'L2', integer=True, minimum=1)
        if nlayer > 20 or num('LAYOR', 'F2', integer=True) != nlayer:
            raise ValueError('SOIL/LAYOR: inconsistent layer counts')
        layers = []
        for i in range(nlayer):
            row = i + 6
            vertices = ids('LAYOR', f'D{i + 10}', points)
            if vertices[0] != vertices[-1]:
                raise ValueError(f'LAYOR!D{i + 10}: polygon must be explicitly closed')
            props = dict(id=i + 1, name=cell('SOIL', f'C{row}'), symbol=cell('SOIL', f'D{row}'),
                         point_ids=vertices, polygon=[points[k] for k in vertices])
            for key, col in [('gamma_t', 'E'), ('gamma_sat', 'F'), ('phi', 'G'), ('cohesion', 'H')]:
                props[key] = num('SOIL', f'{col}{row}', minimum=0)
            if props['phi'] >= 90:
                raise ValueError(f'SOIL!G{row}: phi must be below 90 degrees')
            if props['gamma_sat'] < props['gamma_t']:
                raise ValueError(f'SOIL!F{row}: saturated total unit weight is below moist total unit weight')
            gradient=cell('SOIL', f'I{row}')
            props['cohesion_gradient'] = 0 if gradient in (None,'') else number(gradient,f'SOIL!I{row}')
            props['reference_y'] = cell('SOIL', f'J{row}')
            if props['cohesion_gradient'] != 0:
                raise ValueError('Depth dependent cohesion is not yet supported; no constant replacement is made')
            props['search_pass'] = cell('SOIL', f'K{row}')
            layers.append(props)
        case = num('INPUT', 'F16', integer=True)
        if case not in (1, 2):
            raise ValueError('INPUT!F16: expected static(1) or seismic(2)')
        load_count = num('LOAD', 'G3', integer=True, minimum=0)
        if load_count > 10:
            raise ValueError('LOAD: unsupported load count')
        loads = []
        for row in range(5, 5 + load_count):
            flag = num('LOAD', f'F{row}', integer=True)
            if flag not in (1, 2, 3):
                raise ValueError(f'LOAD!F{row}: unknown case selector')
            load = dict(x1=num('LOAD', f'C{row}'), x2=num('LOAD', f'D{row}'),
                        q=num('LOAD', f'E{row}'), case_selector=flag, active=flag in (case, 3))
            if load['x2'] <= load['x1']:
                raise ValueError(f'LOAD!C{row}: load interval must increase')
            loads.append(load)
        search = dict(type=num('CENTER', 'G4', integer=True),
                      rotation=num('INPUT', 'G39', integer=True),
                      cut_type=num('INPUT', 'F48', integer=True),
                      max_slice_width=num('SETTING', 'F5', minimum=1e-12),
                      min_slip_depth=num('SETTING', 'F6', minimum=0),
                      method=num('INPUT', 'F10', integer=True),
                      zoom_mode=num('SETTING', 'F18', integer=True),
                      zoom_div=num('SETTING', 'F19', integer=True, minimum=1),
                      never_cut=[])
        for key, row in [('x', 14), ('y', 15)]:
            search[key] = dict(start=num('CENTER', f'D{row}'), count=num('CENTER', f'E{row}', integer=True, minimum=0),
                               step=num('CENTER', f'F{row}', minimum=1e-12))
        search['radius'] = dict(start=num('CENTER', 'D19', minimum=1e-12), stop=num('CENTER', 'E19', minimum=1e-12),
                                step=num('CENTER', 'F19', minimum=1e-12))
        never_count = num('CENTER', 'F45', integer=True, minimum=0)
        if never_count > 5:
            raise ValueError('CENTER!F45: exceeds the supported five-line table')
        for row in range(48, 48 + never_count):
            search['never_cut'].append([num('CENTER', f'{col}{row}') for col in 'CDEF'])
        result = dict(schema='exssas-ground/1', source=dict(name=path.name, sha256=before, cells=source_cells),
                      units=dict(length='m', force='kN', stress='kPa', angle='deg'), points=points,
                      ground=ground, water=water, layers=layers, loads=loads,
                      gamma_water=num('SETTING', 'F4', minimum=1e-12), water_outside='ZERO_PRESSURE',
                      source_water_interval='[first_x, last_x)',
                      case='STATIC' if case == 1 else 'SEISMIC',
                      kh=0.0 if case == 1 else num('INPUT', 'H18'), search=search,
                      mechanics=None, physical_supports=None,
                      notes=['Cached workbook safety factors are not calculation inputs.',
                             'Search restrictions are not physical supports.',
                             'E, nu, psi and physical supports require separate engineering assumptions.'])
    finally:
        wb.close()
    if hashlib.sha256(path.read_bytes()).hexdigest() != before:
        raise RuntimeError('Source changed while reading')
    result['audit'] = audit_geometry(result)
    return result


def audit_geometry(ground):
    polygons = [Polygon(layer['polygon']) for layer in ground['layers']]
    if any(not p.is_valid or p.area <= 0 for p in polygons):
        raise ValueError('Invalid/degenerate layer polygon')
    domain = unary_union(polygons)
    total = sum(p.area for p in polygons)
    if domain.geom_type != 'Polygon' or domain.interiors:
        raise ValueError('Layers must form one connected domain without holes')
    tol = max(total, 1) * 1e-9
    if total - domain.area > tol:
        raise ValueError('Overlapping material layers')
    line = LineString(ground['ground'])
    if line.difference(domain.boundary.buffer(1e-8)).length > 1e-7:
        raise ValueError('Ground surface is not on the external domain boundary')
    return dict(area=domain.area, overlap_area=max(0.0, total - domain.area),
                bounds=list(domain.bounds), layers=len(polygons))


def water_level(ground, x):
    points = ground['water']
    if not points[0][0] <= x < points[-1][0]:
        return None
    for a, b in zip(points, points[1:]):
        if a[0] <= x <= b[0]:
            return a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0])
    raise ValueError('Invalid water profile')


def pore_pressure(ground, x, y):
    level = water_level(ground, x)
    return 0.0 if level is None else ground['gamma_water'] * max(level - y, 0)


def _surface_has_water(ground, a, b, tolerance=1e-10):
    """Return whether any positive-width part of a surface edge is wetted.

    Both the surface and each water-profile segment are affine in x. Checking
    their difference at the overlap endpoints covers the whole overlap and
    avoids a sampling-dependent safety bound. The right endpoint of the water
    profile remains half-open, as in water_level. Taking the supremum there
    is intentional because positive pressure immediately before that endpoint
    still wets the surface.
    """
    x0, x1 = a[0], b[0]
    surface_slope = (b[1] - a[1]) / (x1 - x0)
    for wa, wb in zip(ground['water'], ground['water'][1:]):
        lo, hi = max(x0, wa[0]), min(x1, wb[0])
        if hi <= lo:
            continue
        water_slope = (wb[1] - wa[1]) / (wb[0] - wa[0])
        # Work relative to each segment to avoid large intercepts. A profile
        # within the elevation tolerance of the surface cannot certify dryness.
        values = [(wa[1] - a[1]) + water_slope * (x - wa[0])
                  - surface_slope * (x - a[0]) for x in (lo, hi)]
        if max(values) >= -tolerance:
            return True
    return False


def free_face_bounds(ground):
    """Static MC upper limits from infinitesimal dry c=0 surface wedges.

    These bounds concern GLOBAL stability. They are not a minimum-depth circle
    search and are never returned as a matching lower bound or an exact Fs.
    """
    if ground['kh']!=0:return []
    bounds=[]
    for a,b in zip(ground['ground'],ground['ground'][1:]):
        dx=b[0]-a[0];dy=b[1]-a[1]
        if dx<=1e-10 or abs(dy)<=1e-10:continue
        edge=LineString([a,b]);slope=abs(dy/dx)
        for s in ground['layers']:
            if s['cohesion']!=0 or s['phi']<=0 or s['gamma_t']<=0:continue
            if edge.difference(Polygon(s['polygon']).boundary.buffer(1e-8)).length>1e-7:continue
            if any(q['active'] and min(b[0],q['x2'])>max(a[0],q['x1']) for q in ground['loads']):continue
            if _surface_has_water(ground, a, b):continue
            friction=math.tan(math.radians(s['phi']))
            bounds.append(dict(layer=s['id'],segment=[a,b],surface_angle_deg=math.degrees(math.atan(slope)),
                static_fs_upper_limit=friction/slope,
                associated_fs_upper_limit=friction/slope,
                davis_zero_psi_fs_upper_limit=friction*math.sqrt(1/slope**2-1) if slope<1 else 0,
                interpretation='Upper limit approached by an arbitrarily shallow dry cohesionless wedge; global scope only.'))
    return bounds


def partition(ground):
    """Conforming polygons: material, wet/dry and piecewise-affine pressure."""
    xmin, ymin, xmax, ymax = ground['audit']['bounds']
    pieces = []
    wet_shapes = [Polygon([a, b, (b[0], ymin - 1), (a[0], ymin - 1)])
                  for a, b in zip(ground['water'], ground['water'][1:])]
    wet_union = unary_union(wet_shapes)
    for layer in ground['layers']:
        poly = Polygon(layer['polygon'])
        candidates = [(poly.difference(wet_union), False, [0.0, 0.0, 0.0])]
        for shape, (a, b) in zip(wet_shapes, zip(ground['water'], ground['water'][1:])):
            slope = (b[1] - a[1]) / (b[0] - a[0])
            g = ground['gamma_water']
            candidates.append((poly.intersection(shape), True, [g * (a[1] - slope * a[0]), g * slope, -g]))
        for geometry, wet, pressure in candidates:
            polygons = [geometry] if geometry.geom_type == 'Polygon' else list(getattr(geometry, 'geoms', []))
            for p in polygons:
                if p.geom_type != 'Polygon' or p.area < 1e-10:
                    continue
                if p.interiors:
                    raise ValueError('Partition with holes requires explicit decomposition')
                pieces.append(dict(id=len(pieces) + 1, layer=layer['id'], wet=wet,
                                   gamma=layer['gamma_sat'] if wet else layer['gamma_t'],
                                   pressure=pressure, polygon=list(p.exterior.coords)))
    if abs(sum(Polygon(p['polygon']).area for p in pieces) - ground['audit']['area']) > 1e-6:
        raise ValueError('Partition does not conserve area')
    return pieces


def mesh_ground(ground, max_area, *, split_water=True, layer_area=None, surface_band=None,
                max_steiner=20000, quality_angle=None):
    import numpy as np
    import triangle
    if not math.isfinite(max_area) or max_area <= 0:
        raise ValueError('Positive finite mesh area required')
    if isinstance(max_steiner, bool) or not isinstance(max_steiner, int) or not 1 <= max_steiner <= 100000:
        raise ValueError('Steiner point limit must be an integer from 1 to 100000')
    if quality_angle is None:
        quality_angle = 0 if split_water else 15
    if isinstance(quality_angle, bool) or not isinstance(quality_angle, (int, float)) or not math.isfinite(quality_angle) or not 0 <= quality_angle <= 30:
        raise ValueError('Mesh minimum angle must be finite and between 0 and 30 degrees')
    parts = partition(ground) if split_water else [dict(id=s['id'], layer=s['id'], polygon=s['polygon']) for s in ground['layers']]
    if surface_band:
        depth=surface_band['depth']; area=surface_band['area']; selected=set(surface_band['layers'])
        if not math.isfinite(depth) or not math.isfinite(area) or min(depth,area)<=0:
            raise ValueError('Positive finite surface band depth and area required')
        surface=LineString(ground['ground']);subdivided=[]
        for part in parts:
            layer=ground['layers'][part['layer']-1];poly=Polygon(part['polygon'])
            exposed=surface.intersection(Polygon(layer['polygon']).boundary)
            if part['layer'] not in selected or exposed.length<1e-8:
                subdivided.append(part);continue
            cap=exposed.buffer(depth/4,cap_style=2)
            full=exposed.buffer(depth,cap_style=2)
            zones=[(poly.intersection(cap),'cap',area),
                   (poly.intersection(full).difference(cap),'band',area),
                   (poly.difference(full),'bulk',None)]
            for shape,zone,local_area in zones:
                polygons=[shape] if shape.geom_type=='Polygon' else list(getattr(shape,'geoms',[]))
                for polygon in polygons:
                    if polygon.geom_type=='Polygon' and polygon.area>1e-10:
                        if polygon.interiors:raise ValueError('Surface band created a hole')
                        subdivided.append(dict(part,polygon=list(polygon.exterior.coords),surface_zone=zone,local_area=local_area))
        parts=[dict(p,id=i+1) for i,p in enumerate(subdivided)]
    # Noding the union prevents hanging input vertices and partially overlapping segments.
    lines = unary_union([LineString(p['polygon']) for p in parts])
    vertices, segments, lookup = [], [], {}

    def vertex(p):
        key = tuple(round(float(v), 10) for v in p)
        if key not in lookup:
            lookup[key] = len(vertices)
            vertices.append(key)
        return lookup[key]

    for line in ([lines] if lines.geom_type=='LineString' else lines.geoms):
        for a, b in zip(line.coords, list(line.coords)[1:]):
            ia, ib = vertex(a), vertex(b)
            if ia != ib:
                segments.append([ia, ib])
    regions = []
    for p in parts:
        point = Polygon(p['polygon']).representative_point()
        local_area = p.get('local_area') or (layer_area or {}).get(p['layer'], max_area)
        if not math.isfinite(local_area) or local_area <= 0:
            raise ValueError('Positive finite local mesh area required')
        regions.append([point.x, point.y, p['id'], local_area])
    # Acute intersections can cause unbounded quality refinement. Triangle's
    # S switch bounds added vertices; reaching the cap is a failed mesh, not
    # permission to publish a mesh that missed its area/angle request.
    options = 'pAaS' + str(max_steiner)
    if quality_angle:
        options += 'q' + format(quality_angle, '.12g')
    mesh = triangle.triangulate(dict(vertices=np.array(vertices), segments=np.array(segments),
                                     regions=np.array(regions)), options)
    if 'triangles' not in mesh or 'triangle_attributes' not in mesh:
        raise ValueError('Triangulation did not produce an attributed mesh')
    added_vertices = len(mesh['vertices']) - len(vertices)
    if added_vertices >= max_steiner:
        raise ValueError('Steiner point limit reached; area/angle refinement is unresolved. Adjust the mesh request explicitly.')
    xy = mesh['vertices'].tolist()
    tris = mesh['triangles'].tolist()
    attrs = [int(round(float(a[0]))) for a in mesh['triangle_attributes']]
    partmap = {p['id']: p for p in parts}
    area = 0.0
    for tri, attr in zip(tris, attrs):
        poly = Polygon([xy[k] for k in tri])
        if not 0 < attr <= len(parts) or poly.difference(Polygon(partmap[attr]['polygon']).buffer(1e-8)).area > 1e-6:
            raise ValueError('Mesh crossed a material/water interface')
        requested_area = partmap[attr].get('local_area') or (layer_area or {}).get(partmap[attr]['layer'], max_area)
        if poly.area > requested_area * (1 + 1e-8):
            raise ValueError('Triangulation did not meet the requested local maximum area')
        area += poly.area
    if abs(area - ground['audit']['area']) > 1e-5:
        raise ValueError('Mesh does not conserve area')
    return dict(vertices=xy, triangles=tris, attributes=attrs, parts=parts, area=area, max_area=max_area,
                water_conforming=split_water, layer_area=layer_area or {},surface_band=surface_band,
                added_vertices=added_vertices, max_steiner=max_steiner, requested_minimum_angle=quality_angle)


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(f'Preserve previous output: {path}')
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('workbook', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--mesh-area', type=float)
    args = parser.parse_args()
    data = read_ground(args.workbook)
    write_json(args.out, data)
    if args.mesh_area:
        write_json(args.out.with_suffix('.mesh.json'), mesh_ground(data, args.mesh_area))
    print(json.dumps(data['audit']))


if __name__ == '__main__':
    main()
