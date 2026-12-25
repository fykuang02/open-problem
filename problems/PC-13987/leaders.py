"""Post-selection diagnostic for the largest open and closed observations at N = 1000."""
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
import runpy

base=Path(__file__).resolve().parent
lib=runpy.run_path(str(base/'modes.py'))
data=np.loadtxt(base/'samples.txt',skiprows=1)
n=1000
x=data[data[:,0]==n]
with threadpool_limits(limits=1):
    for j in sorted(set([x[:,2].argmax(),x[:,10].argmax()])):
        print('draw',j,'open %.8g closed %.8g'%(x[j,2],x[j,10]))
        e,V=eigh(lib['matrix'](n,int(j)),driver='evd')
        D=abs(e)<=7
        v=V[0]*V[n-1]
        p=V[:-1]**2/(1-V[-1]**2)
        print('  energy   signed endpoint product    photon     IPR     left quarter  right quarter')
        for k in np.argsort(-abs(v)*D)[:4]:
            print('  %.10g % .7g %.5g %.5g %.5g %.5g'%(e[k],v[k],V[-1,k]**2,p[:,k]@p[:,k],
                  p[:n//4,k].sum(),p[-n//4:,k].sum()))
        print('  A B AB %.9g %.9g %.9g'%tuple(x[j,7:10]))
