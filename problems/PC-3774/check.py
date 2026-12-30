import numpy as np
for m in [64,127,256]:
    i=np.arange(m)
    h=i[:,None]-i
    for a in [.25,.5,1.]:
        r=i[:,None]+i+1.
        f=np.minimum(r,2*m-r)**(-a)
        k=(m+np.abs(h))**(-a)
        p=r**(-a)+(2*m-r)**(-a)
        assert np.max(abs(f+k[:,::-1]-p))<1e-12
        b=m//32
        y=-np.linalg.eigvalsh(f)[:b]*np.arange(1,b+1)**2/m**(1-a)
        assert min(y)>0
        print(m,a,'scaled range',float(min(y)),float(max(y)))
