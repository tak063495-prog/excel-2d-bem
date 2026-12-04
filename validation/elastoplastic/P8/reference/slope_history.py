"""Validation-only SRM path checkpoints, recertified from virgin point states.

Displacements alone are stored for every accepted frame. Restoring replays
the material law and checks weak equilibrium and force balance at every frame;
it never treats a saved final displacement as its own material history.
"""
import hashlib
import json
from pathlib import Path
import numpy as np


def source_hashes():
    import elasticbem.constitutive_mc as mc
    import slope_fem
    paths = dict(slope_fem=Path(slope_fem.__file__), constitutive_mc=Path(mc.__file__),
                 slope_history=Path(__file__))
    return {name: hashlib.sha256(path.read_bytes().replace(b'\r\n', b'\n')).hexdigest()
            for name, path in paths.items()}


def frame(state, report):
    F, gravity = state.frames[-1]
    return dict(F=F, gravity=gravity, u=state.u.tolist(), fingerprint=state.fingerprint(), report=report)


def replay(problem, frames):
    parent = problem.initial()
    for row in frames:
        F, load = float(row['F']), float(row['gravity'])
        u = np.array(row['u'], dtype=float)
        if u.shape != (problem.n,) or not np.isfinite(u).all() or np.max(abs(u[problem.fixed])) > 1e-13:
            raise ValueError('Invalid reference displacement or prescribed DOF.')
        if not np.isfinite([F, load]).all() or F <= 0 or not 0 < load <= 1:
            raise ValueError('Invalid reference F/gravity.')
        if parent.frames:
            old_F, old_load = parent.frames[-1]
            if ((old_load < 1 and (load <= old_load or F != old_F))
                    or (old_load == 1 and (load != 1 or F <= old_F))):
                raise ValueError('Nonmonotone reference history or strength before full gravity.')
        residual, trials = problem.evaluate(u, F, load, parent)
        # Use the same strict Newton gate as the original accepted path.
        if np.max(abs(residual[problem.free])) / problem.scale > 1e-12:
            raise ValueError('Saved reference frame is not an equilibrated root.')
        candidate, _ = problem._accept(u, F, load, parent, trials, residual, [])
        if 'fingerprint' in row and candidate.fingerprint() != row['fingerprint']:
            raise ValueError('Reference frame/history fingerprint mismatch.')
        parent = candidate
    return parent


def save(path, problem, h, frames):
    packet = dict(version=1, signature=problem.signature, grid_h=h,
                  material=problem.material, source_hashes=source_hashes(), frames=frames,
                  classification='ACCEPTED_EQUILIBRIA_ONLY; not Fs')
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(packet, indent=2, allow_nan=False), encoding='utf-8', newline='\n')
    temporary.replace(path)


def restore(path, problem, h):
    packet = json.loads(Path(path).read_text(encoding='utf-8'))
    if (packet.get('version') != 1 or packet.get('signature') != problem.signature
            or packet.get('grid_h') != h or packet.get('material') != problem.material
            or packet.get('source_hashes') != source_hashes()):
        raise ValueError('Reference checkpoint model/source mismatch.')
    frames = packet['frames']
    if not isinstance(frames, list) or any(not isinstance(row, dict) or 'fingerprint' not in row for row in frames):
        raise ValueError('Reference checkpoint requires every accepted history fingerprint.')
    return replay(problem, frames), frames
