"""Plot recorded equilibrium branches and incremental kinematics, not Fs."""
import hashlib
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / 'source/elastic_bem_unified'))
from slope_fem import SlopeFEM


def main():
    root = REPO / 'validation/elastoplastic/P8'
    out = root / 'probes/Case3_static_comparison'
    out.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4), constrained_layout=True)
    reports = {}; paths = {}; inputs = {}
    for h in [2., 1., .5]:
        folder = root / f'probes/Case3_independent_FEM_branch_h{h}'
        reports[h] = json.loads((folder / 'report.json').read_text(encoding='utf-8'))
        paths[h] = json.loads((folder / 'displacement_path.json').read_text(encoding='utf-8'))
        assert reports[h]['status'] == 'COMPLETED_ROOT_BRANCH_ONLY'
        rows = [r for r in reports[h]['steps'] if 'control_target' in r]
        axes[0].plot([-r['control_target'] for r in rows], [r['F'] for r in rows], '.-', label=f'P2 FEM h={h:g}')
        for name in ['report.json', 'displacement_path.json']:
            path = folder / name
            inputs[str(path.relative_to(REPO)).replace('\\', '/')] = hashlib.sha256(path.read_bytes().replace(b'\r\n', b'\n')).hexdigest()
    bem = json.loads((root / 'Case3_typed_continuation/report.json').read_text(encoding='utf-8'))
    bem_path = root / 'Case3_typed_continuation/report.json'
    inputs[str(bem_path.relative_to(REPO)).replace('\\', '/')] = hashlib.sha256(bem_path.read_bytes().replace(b'\r\n', b'\n')).hexdigest()
    comparison = []
    for b in bem['steps']:
        target = b['control']['target']
        reference = next(r for r in reports[.5]['steps'] if abs(r.get('control_target', 1.) - target) < 1e-12)
        comparison.append(dict(control_target=target, BEM_F=b['strength_factor'], FEM_h05_F=reference['F'],
                               relative_difference=abs(b['strength_factor']-reference['F'])/reference['F']))
    axes[0].plot([-r['control_target'] for r in comparison], [r['BEM_F'] for r in comparison], 'kx--', label='BEM support h=2')
    axes[0].axhline(1.18, color='gray', ls=':', label='Paper eSPFEM Fs=1.18')
    axes[0].set(xlabel='Downward control displacement (m)', ylabel='Equilibrium strength factor F',
                title='Recorded roots; Fs not certified')
    axes[0].legend(fontsize=8); axes[0].grid(alpha=.2)
    p = SlopeFEM(reports[.5]['material'], .5)
    last, previous = paths[.5][-1], paths[.5][-2]
    delta = np.array(last['u']) - previous['u']
    delta_control = abs(reports[.5]['steps'][-1]['control_target'] - reports[.5]['steps'][-2]['control_target'])
    strain = np.einsum('egij,ej->egi', p.B, (delta/delta_control)[p.dofs])
    shear = np.mean(np.sqrt((strain[:,:,0]-strain[:,:,1])**2+strain[:,:,2]**2), axis=1)
    triangles = np.vstack([p.elements[:,ids] for ids in [[0,3,5], [3,1,4], [5,4,2], [3,4,5]]])
    mesh = mtri.Triangulation(p.x[:,0], p.x[:,1], triangles)
    displacement = np.linalg.norm(delta.reshape(-1,2), axis=1)/delta_control
    artist = axes[1].tripcolor(mesh, displacement, shading='gouraud', cmap='viridis')
    fig.colorbar(artist, ax=axes[1], label='|du| / |du_control|')
    selected = np.flatnonzero((np.arange(len(p.x)) % 17) == 0)
    direction = delta.reshape(-1,2)/np.max(np.linalg.norm(delta.reshape(-1,2),axis=1))
    axes[1].quiver(p.x[selected,0],p.x[selected,1],direction[selected,0],direction[selected,1],
                   color='white',scale=12,width=.004)
    artist = axes[2].tripcolor(mesh, facecolors=np.tile(shear,4), cmap='magma')
    fig.colorbar(artist, ax=axes[2], label='Maximum shear strain increment / |du_control| (1/m)')
    for ax, title in zip(axes[1:], ['Incremental displacement, FEM h=0.5', 'Incremental total strain, FEM h=0.5']):
        ax.set(xlabel='x (m)', ylabel='y (m)', title=title, xlim=(0,20), ylim=(0,10)); ax.set_aspect('equal')
    fig.savefig(out / 'equilibrium_and_kinematics.png', dpi=170)
    fig.savefig(out / 'equilibrium_and_kinematics.svg')
    svg = out / 'equilibrium_and_kinematics.svg'
    svg.write_text('\n'.join(line.rstrip() for line in svg.read_text(encoding='utf-8').splitlines())+'\n', encoding='utf-8', newline='\n')
    final = {str(h): reports[h]['steps'][-1]['F'] for h in reports}
    result = dict(status='DIAGNOSTIC_ONLY', Fs=None, common_control_comparison=comparison,
                  final_F_at_common_control=final, fine_mesh_F_relative_difference=abs(final['1.0']-final['0.5'])/final['0.5'],
                  kinematic_increment_control_m=delta_control, source_hashes=inputs,
                  scope='Independent global P2 assembly, shared MC law; total incremental strain plotted, not plastic strain; no stability or collapse certificate')
    (out / 'report.json').write_text(json.dumps(result, indent=2), encoding='utf-8', newline='\n')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    main()
