"""Exact state enumeration, compensated martingale variance and two entropy rates."""
import numpy as np
from math import log,sqrt,pi
a,b=3.,1.
delta=(a-b)**2/(a+b)
for f in [.5,1.,2.]:
 u=f*delta/log(2)
 p,m=2*u,u
 # Lattice ring with distinct neighbors. Signs 0 and 1 reverse hop preferences.
 for L in [3,7,19]:
  N=2*L
  Q=np.zeros((N,N))
  for x in range(L):
   for s in [0,1]:
    i=2*x+s
    Q[i,i^1]=[a,b][s]
    Q[i,2*((x+1)%L)+s]=[p,m][s]
    Q[i,2*((x-1)%L)+s]=[m,p][s]
  escape=Q.sum(1)
  weights=np.tile([b,a],L)/((a+b)*L)
  assert np.max(abs(weights@(Q-np.diag(escape))))<1.e-12
  R=Q.T*weights[None,:]/weights[:,None]
  k=np.arange(N)^1
  mask=Q>0
  sigma=np.sum((weights[:,None]*Q)[mask]*np.log(Q[mask]/R[mask]))
  assert abs(sigma-f*delta)<1e-12
  g=np.zeros_like(Q)
  g[mask]=np.log(R[k][:,k][mask]/R[mask])
  h=(Q*g).sum(1)+escape-escape[k]
  G=Q-np.diag(escape)
  bias=weights@h
  assert abs(bias-(sigma-delta))<1e-12
  H=np.linalg.solve(G+weights[None,:],bias-h)
  V=weights@(Q*(g+H[None,:]-H[:,None])**2).sum(1)
  assert abs(V-((p+m)*log(2)**2+8*a*b*(a-b)**2/(a+b)**3))<1e-11
 print('sigma %.3f lost rate %.3f sqrt coefficient %.6f'%(sigma,max(0,sigma-delta),sqrt(V/(2*pi)) if f==1 else 0))
