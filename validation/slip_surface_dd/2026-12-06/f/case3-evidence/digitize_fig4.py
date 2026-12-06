# Jia 2024 Fig.4 の画素読み取り（概算、±0.2〜0.3 m 程度の読み取り誤差を想定）。数値計算ではない。
# 300 dpi で描画した p.9 から各パネルを切り出し、灰色領域の左端・右端・上端・下端と法尻の段から 20 m×10 m に換算する。
import numpy as np
from PIL import Image
im=np.asarray(Image.open('hi-09.png').convert('RGB')).astype(int)
# 各パネルの切り出し（凡例を含まないよう右端を領域の右端で止める）
boxes={'a(Case1)':(670,351,1363,690),'c(Case3)':(670,752,1363,1091),'b(Case2)':(1500,351,2200,690),'d(Case4)':(1500,752,2200,1091)}
for k,(x0,y0,x1,y1) in boxes.items():
    a=im[y0:y1,x0:x1]; r,g,b=a[...,0],a[...,1],a[...,2]
    grey=(abs(r-g)<14)&(abs(g-b)<16)&(r>150)&(r<230)
    blue=(b>r+20)&(b>g)
    dom=grey|blue
    left=int(np.median([np.where(dom[y])[0].min() for y in range(120,300) if dom[y].any()]))
    # right edge of the domain = mode of row right-ends in lower half (bench rows), excluding legend columns
    ends=[]
    for y in range(230,320):
        xs=np.where(dom[y])[0]
        if len(xs): 
            # take first long run from left
            runs=np.split(xs,np.where(np.diff(xs)>3)[0]+1); ends.append(runs[0].max())
    right=int(np.median(ends))
    rows=[y for y in range(a.shape[0]) if dom[y,left+5:left+50].sum()>30]
    top,bot=min(rows),max(rows)
    sx=(right-left)/20.0; sy=(bot-top)/10.0
    X=lambda p:(p-left)/sx; Y=lambda p:10-(p-top)/sy
    # bench level: first domain row at column near right edge
    colr=right-10; bench=np.where(dom[:,colr])[0].min()
    msk=blue.copy(); msk[:, right+1:]=False
    yy,xx=np.where(msk); P=np.c_[X(xx),Y(yy)]
    print(f"{k}: left={left} right={right} top={top} bot={bot} → {sx:.1f}×{sy:.1f} px/m, 段の高さ y={Y(bench):.2f}（正しくは 4.00）")
    print(f"   塑性色の最深 y={P[:,1].min():.2f}；y<0.3 m の画素 {np.sum(P[:,1]<0.3)}" + (f"（x={P[P[:,1]<0.3,0].min():.1f}〜{P[P[:,1]<0.3,0].max():.1f} m）" if np.sum(P[:,1]<0.3) else ''))
    for xs_ in (6,8,10,12,14,15,16,16.5,17,18):
        col=P[np.abs(P[:,0]-xs_)<0.06]
        if len(col):
            ys_=np.sort(col[:,1]); segs=np.split(ys_,np.where(np.diff(ys_)>0.3)[0]+1)
            print(f"     x={xs_:4.1f} m: 塑性色の y 区間 " + ', '.join(f"{s.min():.2f}〜{s.max():.2f}" for s in segs))
