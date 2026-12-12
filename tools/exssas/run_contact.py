"""Layered EXSSAS ground -> prescribed-pressure BEM closed-contact Fs trials.

An explicitly specified circular cut is tested. An unqualified trial is never
reported as collapse, and this is not a global minimum search or an EXSSAS LEM.
"""
import argparse
import copy
from collections import defaultdict
import json
import math
from pathlib import Path
import sys

import numpy as np
from shapely import set_precision
from shapely.geometry import LineString, Point, Polygon
from shapely.geometry.polygon import orient
from shapely.ops import polygonize, unary_union
from shapely.ops import nearest_points

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'source/elastic_bem_unified'))
from elasticbem.slip_surface_dd.geometry import polygon_region
from elasticbem.slip_surface_dd.contact import ClosedInterface, Coulomb
from elasticbem.slip_surface_dd.srm import continue_strength
from exssas_ground import partition, read_ground, write_json, layer_arguments, layer_overrides, layer_settings


def contact_model(ground, circle, *, young, poisson, spacing, arc_spacing,moving_polygon=None,body_patches=False,contact_spacing=None,bonded_only=False,boundary_refinement=None,layer_materials=None):
    overrides = layer_overrides(ground, layer_materials)
    if ground['kh'] != 0:
        raise ValueError('Static import only; seismic force is not silently discarded')
    if not np.isfinite([*(circle or []), young, poisson, spacing, arc_spacing]).all() or min(young, spacing, arc_spacing) <= 0 or not -1 < poisson < .5:
        raise ValueError('Invalid circle, elastic constants or discretization')
    parts = partition(ground)
    if bonded_only:
        if circle is not None or moving_polygon is not None or contact_spacing is not None:raise ValueError('Bonded continuum model does not take a selected cut or contact spacing')
        disk=None
    elif moving_polygon is not None:
        disk=Polygon(moving_polygon)
        if not disk.is_valid or disk.area<=0:raise ValueError('Valid nonempty moving polygon required')
    else:
        cx,cy,radius=circle
        if radius<=0:raise ValueError('Positive circle radius required')
        n = max(32, math.ceil(2*math.pi*radius/arc_spacing))
        disk = Polygon([(cx+radius*math.cos(t),cy+radius*math.sin(t)) for t in np.linspace(0,2*math.pi,n,endpoint=False)])
    # The final panel builder already stores 9 decimal places. Apply that
    # precision before noding as well, so nominally collinear cut mouths do
    # not leave 1-ulp loops or disappear during polygonization.
    if disk is not None:disk=set_precision(disk,1e-9)
    if moving_polygon is not None:
        mouths=list(disk.exterior.coords[:-1])
        for part in parts:
            ring=part['polygon'][:-1];noded=[]
            for a,b in zip(ring,ring[1:]+ring[:1]):
                a=np.asarray(a);b=np.asarray(b);d=b-a;length=float(d@d);inside=[]
                if length<=1e-20:continue
                for q in mouths:
                    delta=np.asarray(q)-a;t=float(delta@d/length)
                    if 1e-10<t<1-1e-10 and abs(d[0]*delta[1]-d[1]*delta[0])<=2e-9*math.sqrt(length):inside.append((t,q))
                noded.append(tuple(a));noded.extend(q for t,q in sorted(inside))
            part['polygon']=noded+[noded[0]]
    boundaries = [set_precision(LineString(p['polygon']),1e-9) for p in parts]
    domain = set_precision(unary_union([Polygon(p['polygon']) for p in parts]),1e-9)
    if body_patches and ground['water']:
        xmin,ymin,xmax,ymax=ground['audit']['bounds']
        boundaries.extend(LineString([(x,ymin-1),(x,ymax+1)]) for x in [ground['water'][0][0],ground['water'][-1][0]])
    if moving_polygon is not None and disk.difference(domain).area>1e-8:raise ValueError('Moving polygon must remain inside the source domain')
    cut = None if bonded_only else disk.boundary.intersection(domain)
    if not bonded_only and (cut.is_empty or cut.length == 0 or domain.intersection(disk).area < 1e-8 or domain.difference(disk).area < 1e-8):
        raise ValueError('Circle does not cut the ground into nonempty pieces')
    refine=boundary_refinement
    if refine is not None:
        for points,h,grading in refine:
            points=np.asarray(points)
            if points.ndim!=2 or points.shape[1]!=2 or len(points)==0 or not np.isfinite(points).all() or not np.isfinite([h,grading]).all() or h<=0 or grading<0:raise ValueError('Finite points and positive boundary spacing with nonnegative grading required')
    if contact_spacing is not None:
        if not np.isfinite(contact_spacing) or contact_spacing<=0:raise ValueError('Positive contact panel spacing required')
        lines=[cut] if cut.geom_type=='LineString' else [line for line in cut.geoms if line.geom_type=='LineString']
        points=[line.interpolate(t).coords[0] for line in lines for t in np.linspace(0,line.length,max(2,math.ceil(line.length/contact_spacing)+1))]
        rule=(points,contact_spacing,.5)
        refine=[*refine,rule] if refine is not None else rule
    faces = list(polygonize(unary_union(boundaries if bonded_only else [*boundaries, cut])))
    pieces = []
    for face in faces:
        pt = face.representative_point()
        owner = next((p for p in parts if Polygon(p['polygon']).covers(pt)), None)
        if owner is None:
            continue
        if face.interiors:raise ValueError('Cut produced a multiply connected region; no hole may be discarded.')
        # Round only at numerical geometry precision, retain all original data
        # and both sides of each conforming interface.
        coords = [(round(x,9),round(y,9)) for x,y in orient(face,sign=1).exterior.coords[:-1]]
        pieces.append(dict(owner=owner, vertices=coords, moving=False if bonded_only else disk.covers(pt)))
    if body_patches:
        # Merge only continuous-pressure subdomains of the same physical
        # material. Profile endpoints retain explicit interfaces for jumps.
        groups=defaultdict(list)
        ends=[ground['water'][0][0],ground['water'][-1][0]] if ground['water'] else []
        for piece in pieces:
            polygon=Polygon(piece['vertices']);x=polygon.representative_point().x
            groups[(piece['owner']['layer'],piece['moving'],sum(x>=e for e in ends))].append(polygon)
        merged=[]
        for (layer,moving,_),polygons in groups.items():
            union=unary_union(polygons)
            for polygon in ([union] if union.geom_type=='Polygon' else union.geoms):
                if polygon.interiors:raise ValueError('Body partition leaves a multiply connected elastic region.')
                patches=[]
                for part in parts:
                    if part['layer']!=layer:continue
                    intersection=Polygon(part['polygon']).intersection(polygon)
                    for p in ([intersection] if intersection.geom_type=='Polygon' else getattr(intersection,'geoms',[])):
                        if p.geom_type=='Polygon' and p.area>1e-14:
                            patches.append(dict(polygon=list(p.exterior.coords),pressure=part['pressure'],gamma_total=part['gamma']))
                merged.append(dict(owner=dict(layer=layer),moving=moving,
                                   vertices=list(orient(polygon,sign=1).exterior.coords[:-1]),body_patches=patches))
        pieces=merged
    # Polygon merging may remove a collinear node on only one side of an
    # interface. Insert every shared boundary vertex before panel meshing.
    points=sorted({tuple(round(v,9) for v in xy) for p in pieces for xy in p['vertices']})
    for piece in pieces:
        ring=[];vertices=piece['vertices']
        for a,b in zip(vertices,vertices[1:]+vertices[:1]):
            a=np.asarray(a);b=np.asarray(b);d=b-a;length=float(d@d)
            if length<=1e-20:continue
            interior=[]
            for q in points:
                delta=np.asarray(q)-a;t=float(delta@d/length)
                if 1e-10<t<1-1e-10 and abs(d[0]*delta[1]-d[1]*delta[0])<=2e-9*math.sqrt(length):interior.append((t,q))
            ring.append(tuple(round(v,9) for v in a));ring.extend(q for t,q in sorted(interior))
        piece['vertices']=ring
    polygons=[Polygon(p['vertices']) for p in pieces]
    union=unary_union(polygons)
    if abs(sum(p.area for p in polygons)-union.area)>1e-6 or domain.symmetric_difference(union).area>1e-6:
        raise ValueError('Mechanical partition overlaps or changes the ground area.')
    edges = defaultdict(list)
    def key(a,b):
        return tuple(sorted((tuple(a),tuple(b))))
    for region, p in enumerate(pieces):
        v = p['vertices']
        for side, (a,b) in enumerate(zip(v,v[1:]+v[:1])):
            edges[key(a,b)].append((region,side))
    xmin,ymin,xmax,_ = ground['audit']['bounds']
    regions, sides = [], []
    for rid,p in enumerate(pieces):
        cond = []
        v = p['vertices']
        for a,b in zip(v,v[1:]+v[:1]):
            adjacent = edges[key(a,b)]
            if len(adjacent)==2:
                cond.append(None)
            elif len(adjacent)!=1:
                raise ValueError('Nonmanifold partition boundary')
            elif abs(a[1]-ymin)<1e-8 and abs(b[1]-ymin)<1e-8:
                cond.append((['u','u'],[0,0]))
            elif (abs(a[0]-xmin)<1e-8 and abs(b[0]-xmin)<1e-8) or (abs(a[0]-xmax)<1e-8 and abs(b[0]-xmax)<1e-8):
                cond.append((['u','t'],[0,0]))
            else:
                q = 0
                lo,hi = sorted([a[0],b[0]])
                for load in ground['loads']:
                    if not load['active'] or hi-lo<1e-10:
                        continue
                    overlap = max(0,min(hi,load['x2'])-max(lo,load['x1']))
                    if overlap and abs(overlap-(hi-lo))>1e-7:
                        raise ValueError('Split ground geometry at load endpoints before BEM conversion')
                    if overlap:
                        q += load['q']*(hi-lo)/math.dist(a,b)
                cond.append((['t','t'],[0,-q]))
        owner = p['owner']
        _,px,py = owner.get('pressure',[0,0,0])
        body = np.array([-px,-owner.get('gamma',0)-py])
        elastic = overrides.get(str(owner["layer"]), {})
        mat = dict(E=elastic.get("E", young),nu=elastic.get("nu", poisson),gamma=float(np.linalg.norm(body)),
                   gravity_direction=body.tolist() if np.any(body) else [0,-1],
                   **({} if body_patches else dict(gamma_total=owner['gamma'],pore_pressure_affine=owner['pressure'])))
        region, region_sides = polygon_region(f'piece_{rid}',v,cond,mat,spacing,refine=refine)
        if body_patches:region['body_patches']=p['body_patches']
        regions.append(region); sides.append(region_sides)
    interfaces=[]
    for adjacent in edges.values():
        if len(adjacent)!=2:
            continue
        (a,i),(b,j)=adjacent
        interfaces.append(dict(region_a=f'piece_{a}',region_b=f'piece_{b}',
                               elements_a=sides[a][i],elements_b=sides[b][j][::-1],
                               contact=pieces[a]['moving']!=pieces[b]['moving']))
    return dict(dimension=2,state='plane_strain',element_order=2,regions=regions,interfaces=interfaces), pieces


def serial(value):
    if isinstance(value,np.ndarray):return value.tolist()
    if isinstance(value,np.generic):return value.item()
    raise TypeError(type(value).__name__)


def numerical_water_snap(ground, tolerance):
    """Explicit, bounded water discretization approximation; source stays intact."""
    if not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError('Water snap tolerance must be finite and nonnegative')
    result=copy.deepcopy(ground)
    boundary=unary_union([Polygon(s['polygon']).boundary for s in ground['layers']])
    changes=[]
    for i,p in enumerate(ground['water'][1:-1],1):
        q=nearest_points(Point(p),boundary)[1]
        distance=Point(p).distance(q)
        if 1e-10 < distance <= tolerance:
            result['water'][i]=[q.x,q.y]
            changes.append(dict(index=i,original=p,approximated=[q.x,q.y],distance_m=distance))
    result['water_discretization']=dict(tolerance_m=tolerance,changes=changes,
        notes='Only internal water vertices are approximated. Domain, ground, materials and profile X endpoints are preserved.')
    return result


def paired_pressures(problem, pieces, body_patches):
    """Read each side's BIE pressure; a partial profile may jump at the cut."""
    values=[]
    for r,i,s,j in problem.pairs:
        pair=[]
        for region,node in [(r,i),(s,j)]:
            data=problem.regions[region]
            if body_patches:
                value=float(data['patch_pressure'][node])
            else:
                x,y=data['mesh'].x[node]
                c,px,py=pieces[region]['owner']['pressure']
                value=max(0,c+px*x+py*y)
            if not np.isfinite(value):raise ValueError('Finite interface pore pressure required')
            pair.append(value)
        values.append(pair)
    return np.asarray(values,dtype=float).reshape(-1,2)


def dry_opening_violation(problem, pressures, tolerance=1e-9):
    """Return both pressures and coordinates at the most pressurized pair."""
    if not pressures.size or float(pressures.max())<=tolerance:return None
    index=int(np.argmax(pressures)//2);r,i,s,j=problem.pairs[index]
    return dict(pair=index,pressure_a=float(pressures[index,0]),pressure_b=float(pressures[index,1]),
                point_a=problem.regions[r]['mesh'].x[i].tolist(),
                point_b=problem.regions[s]['mesh'].x[j].tolist(),tolerance=tolerance)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('workbook',type=Path)
    p.add_argument('--out',required=True,type=Path)
    cut_args=p.add_mutually_exclusive_group(required=True)
    cut_args.add_argument('--circle',nargs=3,type=float,metavar=('XC','YC','R'))
    cut_args.add_argument('--moving-polygon',type=Path,help='JSON coordinates or a native witness.json containing wedge coordinates')
    p.add_argument('--young',required=True,type=float)
    p.add_argument('--poisson',required=True,type=float)
    layer_arguments(p)
    p.add_argument('--spacing',type=float,default=8)
    p.add_argument('--arc-spacing',type=float,default=.75)
    p.add_argument('--contact-spacing',type=float,help='Grade conforming panels toward the cut without changing its geometry')
    p.add_argument('--factors',required=True,nargs='+',type=float)
    p.add_argument('--backend',choices=['dense','gravity_fmm','fmm','auto'],default='gravity_fmm')
    p.add_argument('--equilibrium-compatibility',action='store_true',help='Experimental dense equilibrium equations; raw collocation defects are reported')
    p.add_argument('--water-snap',type=float,default=0,help='Explicit water discretization tolerance in m (default 0: exact source)')
    p.add_argument('--opening',action='store_true',help='Dry-cut unilateral opening and friction, fixed-Fs trials')
    p.add_argument('--contact-milp',action='store_true',help='Bounded disjunctive candidate search after Newton/pivot failure; retains physical audits')
    p.add_argument('--contact-jump-bound',type=float,default=.001,help='MILP slip/gap search bound as a fraction of model length')
    p.add_argument('--contact-traction-bound',type=float,default=.1,help='MILP traction search bound as a fraction of E')
    p.add_argument('--body-patches',action='store_true',help='Integrate continuous-pressure body partitions without thin elastic water regions')
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    g=read_ground(a.workbook)
    g=numerical_water_snap(g,a.water_snap)
    moving=None
    if a.moving_polygon:
        moving=json.loads(a.moving_polygon.read_text(encoding='utf8'))
        if isinstance(moving,dict):moving=moving['wedge']
    model,pieces=contact_model(g,a.circle,young=a.young,poisson=a.poisson,spacing=a.spacing,arc_spacing=a.arc_spacing,moving_polygon=moving,body_patches=a.body_patches,contact_spacing=a.contact_spacing,layer_materials=layer_settings(a))
    if a.equilibrium_compatibility:
        if a.backend not in ('dense','gravity_fmm'):
            p.error('Equilibrium compatibility requires a dense operator backend')
        model['equilibrium_compatibility']=True
    write_json(a.out/'ground.json',g); write_json(a.out/'bem.json',model)
    print('Constructing',len(pieces),'regions',sum(len(r['elements']) for r in model['regions']),'panels',flush=True)
    problem=ClosedInterface(model,backend=a.backend)
    cohesion=[];friction=[]
    for r,i,_,_ in problem.pairs:
        owner=pieces[r]['owner']; s=g['layers'][owner['layer']-1]
        cohesion.append(s['cohesion']);friction.append(math.tan(math.radians(s['phi'])))
    pressures=paired_pressures(problem,pieces,a.body_patches)
    # Closed contact retains its existing side-A representative pressure.
    # The dry-opening qualification must independently inspect both sides.
    pressure=pressures[:,0]
    law=Coulomb(np.array(cohesion),np.array(friction))
    if a.opening:
        from elasticbem.slip_surface_dd.opening import OpeningInterface
        from elasticbem.slip_surface_dd.srm import StrengthTrial,force_balance
        from scipy.optimize import root
        violation=dry_opening_violation(problem,pressures)
        if violation is not None:
            write_json(a.out/'opening_pressure_rejection.json',violation)
            p.error('Pressurized opening is not qualified: '+json.dumps(violation))
        opening=OpeningInterface(problem)
        pt=pg=np.zeros(problem.count)
        history=[]
        for factor in a.factors:
            if not np.isfinite(factor) or factor<=0 or (history and factor<=history[-1].factor):
                p.error('Factors must be strictly increasing and positive')
            def residual(x,jacobian=False):
                value=opening.residual(law,pt,pg,x[:problem.count],x[problem.count:],1/factor,jacobian)
                return value[1] if jacobian else value
            solved=root(residual,np.zeros(2*problem.count),jac=lambda x:residual(x,True),options={'xtol':1e-10})
            result,gap=opening.finish(law,pt,pg,solved.x,1/factor,solved.nfev)
            if not result.report['converged']:
                pivot=opening.pivot_solve(law,pt,pg,1/factor)
                if pivot is not None:
                    result,gap=opening.finish(law,pt,pg,pivot[0],1/factor,-1)
                else:
                    result.report['pivot']=opening.pivot_info
            if not result.report['converged'] and a.contact_milp:
                from elasticbem.slip_surface_dd.bounded_contact import candidate
                state,info=candidate(opening,law,pt,pg,1/factor,jump_bound=a.contact_jump_bound,traction_bound=a.contact_traction_bound)
                if state is not None:
                    checked,checked_gap=opening.finish(law,pt,pg,state,1/factor,-2)
                    info['candidate_converged']=checked.report['converged']
                    if checked.report['converged']:result,gap=checked,checked_gap
                result.report['bounded_contact']=info
            force=force_balance(problem,result)
            accepted=result.report['converged'] and max(r['relative_error'] for r in force)<=1e-7
            history.append(StrengthTrial(factor,result,force,accepted))
            if not accepted:break
            pt=result.jump.copy();pg=gap.copy()
    else:
        history=continue_strength(problem,law,a.factors,pore_pressure=pressure)
    result=dict(method='BEM fixed-cut dry opening/contact continuation' if a.opening else 'BEM fixed-cut closed-contact strength continuation',circle=a.circle,
                global_safety_factor=None,global_status='UNRESOLVED_FIXED_CUT_ONLY',
                source_sha256=g['source']['sha256'],assumed_E=a.young,assumed_nu=a.poisson,
                water_discretization=g['water_discretization'],equilibrium_compatibility=a.equilibrium_compatibility,
                body_patches=a.body_patches,
                physical_supports='base XY, left/right X',external_water='AUTO hydrostatic',
                moving_polygon=moving,
                arc_chord_sag_bound=a.circle[2]*(1-math.cos(math.pi/max(32,math.ceil(2*math.pi*a.circle[2]/a.arc_spacing)))) if a.circle else 0,
                trials=[h.diagnostics() for h in history],
                interpretation='Accepted factors are qualified equilibrium trials for this cut; failure to qualify is not proof of collapse.')
    (a.out/'result.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,default=serial,allow_nan=False)+'\n',encoding='utf8')
    for h in history:
        report=h.result.report
        print('Fs',h.factor,'accepted',h.accepted,'contact',report['converged'],
              'force',max(r['relative_error'] for r in h.force),
              'raw BIE',max((r['raw_collocation_relative'] for r in report.get('equilibrium_compatibility',[])),default=0),flush=True)


if __name__=='__main__':main()
