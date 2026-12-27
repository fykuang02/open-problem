import numpy as np
rng=np.random.default_rng(15655)
tests=0
for n in (3,4,5,16):
    A=np.eye(n)+np.roll(np.eye(n),1,0)+np.roll(np.eye(n),-1,0)
    for _ in range(100):
        u,v=rng.normal(size=(2,n,3))
        u/=np.linalg.norm(u)
        v/=np.linalg.norm(v)
        p=(u*u).sum(1)
        q=(v*v).sum(1)
        z=(u*v).sum(1)
        x=p@A@p+q@A@q-2*z@A@z
        y=2*(p@A@p+q@A@q)-4*z@np.sqrt((A@p)*(A@q))+.5*np.sum((p-q)**2)
        assert x<=y+1e-12
        loss=np.sum((np.sqrt(p)-np.sqrt(A@p/3))**2)
        assert (p.max()-1/n)**4<=1024*loss+1e-12
        tests+=1
print('increment and deficit tests',tests)
