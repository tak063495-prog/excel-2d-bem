# 保存済み上界速度場（rpfem accuracy_20261013/native_seeds）の読み取りのみ。新しい計算ではない。
import numpy as np,sys
for c in ['P01A','P01N','P02A','P02N','P03A','P03N','P04A','P04N']:
    try:
        m=np.load(f'{c}_best_upper_mesh.npz'); f=np.load(f'{c}_best_upper_field.npz')
    except Exception as e: print(c,'missing'); continue
    xy=m['xy']; tri=m['tri']; ne=len(tri); x=f['x']
    v=x[:12*ne].reshape(ne,6,2)
    vv=np.linalg.norm(v[:,:3,:],axis=2)    # 頂点3点（仮定：先頭3点が頂点）
    ve=vv.mean(1); vmax=ve.max()
    cen=xy[tri].mean(1)
    out=[c,f"fs={float(f['fs']):.4f}",f"ne={ne}"]
    for thr in (0.5,0.1,0.02):
        sel=ve>thr*vmax
        ymin=xy[tri[sel]][:,:,1].min(); xs=xy[tri[sel]][:,:,0]
        out.append(f"|v|>{thr:g}max: ymin={ymin:.2f} x={xs.min():.2f}..{xs.max():.2f} n={sel.sum()}")
    # 底面付近（y<0.5）の最大速度比
    bot=cen[:,1]<0.75
    out.append(f"base(y<0.75) max|v|/vmax={ve[bot].max()/vmax:.3f}")
    print(' | '.join(out))
