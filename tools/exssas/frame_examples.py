"""Small, reproducible soil-structure interaction examples.

The examples are two-dimensional, unit-width idealisations.  They are useful
for checking load paths and contact state transitions, not for design.
"""
import json
import numpy as np


def retaining_wall(height=4.0, pressure_top=0.0, pressure_base=40.0):
    """Cantilever wall with a fixed toe and linearly varying lateral pressure."""
    if height <= 0:
        raise ValueError("height must be positive")
    nodes = [[0.0, -i*height/4] for i in range(5)]
    elements = [dict(a=i, b=i+1, EA=2.0e7, EI=1.2e5,
                     distributed=[pressure_base + (pressure_top-pressure_base)*i/4, 0.0],
                     distributed_end=[pressure_base + (pressure_top-pressure_base)*(i+1)/4, 0.0])
                for i in range(4)]
    return dict(name="retaining_wall", assumption="unit-width cantilever, fixed toe",
                nodes=nodes, elements=elements,
                loads=[], constraints=[dict(node=0, ux=0.0, uy=0.0, rotation=0.0)],
                contacts=[])


def laterally_loaded_pile(length=6.0, lateral_force=20.0, spring_kn=2500.0,
                          spring_kt=1200.0):
    """Vertical pile with horizontal Winkler springs at each soil station."""
    if length <= 0 or min(spring_kn, spring_kt) <= 0:
        raise ValueError("length and spring stiffnesses must be positive")
    nodes = [[0.0, i*length/6] for i in range(7)]
    elements = [dict(a=i, b=i+1, EA=3.0e7, EI=8.0e4) for i in range(6)]
    contacts = [dict(node=i, normal=[direction, 0.0], kn=spring_kn, kt=spring_kt,
                     mu=0.0, gap=0.0) for i in range(1, 6) for direction in (1., -1.)]
    return dict(name="laterally_loaded_pile", assumption="unit-width beam with opposing linear springs",
                nodes=nodes, elements=elements, loads=[dict(node=0, Fx=lateral_force)],
                constraints=[dict(node=6, ux=0.0, uy=0.0, rotation=0.0)],
                contacts=contacts)


def tunnel_lining(radius=3.0, pressure=15.0, spring_kn=5000.0, spring_kt=5000.0):
    """Eight-node lining under internal pressure with radial elastic ground springs."""
    if radius <= 0 or min(spring_kn, spring_kt) <= 0:
        raise ValueError("radius and spring stiffnesses must be positive")
    nodes = [[radius*np.cos(a), radius*np.sin(a)] for a in np.linspace(0, 2*np.pi, 9)[:-1]]
    elements = [dict(a=i, b=(i+1) % 8, EA=2.5e7, EI=1.0e5) for i in range(8)]
    contacts = []
    for i, (x, y) in enumerate(nodes):
        n = np.array([x, y])/radius
        contacts.append(dict(node=i, normal=n.tolist(), kn=spring_kn, kt=spring_kt,
                             mu=0.0, gap=0.0))
    return dict(name="tunnel_lining", assumption="internal pressure on a unit-width polygonal ring, outward springs, one tangential restraint",
                nodes=nodes, elements=elements,
                loads=[dict(node=i, Fx=pressure*nodes[i][0]*np.sin(np.pi/4),
                            Fy=pressure*nodes[i][1]*np.sin(np.pi/4)) for i in range(8)],
                constraints=[dict(node=0, uy=0.0)],
                contacts=contacts)


def as_json(value):
    return json.loads(json.dumps(value, allow_nan=False))
