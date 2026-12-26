import numpy as np
from math import sqrt, pi

E=np.array([[1.,0.],[.5,sqrt(.75)],[-.5,sqrt(.75)]])
for m in (32,64,128,256):
    x,y=np.mgrid[0:m,0:m]*2*pi/m
    b=4*np.sin(np.stack((x,y,y-x),axis=-1)/2)**2
    w,V=np.linalg.eigh(72*np.einsum("...a,ai,aj->...ij",b,E,E))
    assert np.max(w[0,0])==0
    assert np.all(w.reshape(-1,2)[1:,0]>0)
    trace=b.sum(axis=2)
    assert np.min(w[...,0]-72*trace/6)>-1e-9
    a=np.sort(w.ravel())[2:]
    level=a[len(a)//10-1]
    weights=np.divide(b[...,0,None],w,out=np.zeros_like(w),
                      where=(w>0)&(w<=level+1e-9))
    C=5*np.einsum("...ij,...j,...kj->ik",V,weights,V,optimize=True)/m**2
    vals=np.linalg.eigvalsh(C)
    assert vals[0]>0
    print(m,"cut and bond variances per energy density",
          *(format(t,".6f") for t in (level,*vals)))
