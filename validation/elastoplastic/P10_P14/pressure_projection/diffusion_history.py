import numpy as np
from scipy.interpolate import CubicSpline
from verify_hydro import box, wall, insulated, constant, support, HydraulicRegion, FluidHistoryCell, backward_euler_seepage
for n, steps in ((2,32), (4,32), (8,32), (8,16), (8,64)):
 mesh=box(2,n)
 bc=insulated(mesh)
 for j in wall(mesh,1.):bc[j]=('pressure',0.)
 k=.02; S=.001; T=.2; dt=T/steps
 old=constant(1.)
 grid=np.linspace(0,1,4*n+1); x=np.column_stack((grid[1:-1],np.full(len(grid)-2,.5)))
 cumulative=0.
 for step in range(steps):
  oldp=lambda y: 9.81*(1-y[:,0])+old(y[:,0])
  hist=FluidHistoryCell(support(2),oldp,constant(0),constant(0))
  sol=backward_euler_seepage([HydraulicRegion(mesh,k,bc)],(),[[hist]],[S],[0],dt,vertical=[1.,0.])
  inside=sol.evaluate(0,x)[1]-9.81*(1-x[:,0])
  left=np.mean(np.concatenate([sol.pressure[0][e*mesh.nfield:(e+1)*mesh.nfield] for e in wall(mesh,0.)]))-9.81
  old=CubicSpline(grid,np.r_[left,inside,0.],bc_type=((1,0.),(2,0.)))
  cumulative+=dt*sol.net_boundary_flux[0]
 m=(np.arange(100)+.5)*np.pi
 amp=2*(-1.)**np.arange(len(m))/m*np.exp(-k*m*m*T/(9.81*S))
 exact=np.cos(np.outer(grid,m))@amp
 drainage=S*(1-np.sum(amp*np.sin(m)/m))
 print(n,steps,abs(S*(old.integrate(0,1)-1)+cumulative)/max(cumulative+S*(1-old.integrate(0,1)),1.e-12),np.linalg.norm(old(grid)-exact)/np.linalg.norm(exact),abs(cumulative-drainage)/drainage,flush=True)
