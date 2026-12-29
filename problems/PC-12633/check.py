import numpy as np
for L in (4,5,8,12):
    k=np.fft.fftfreq(L)
    a,b=np.meshgrid(k,k)
    g=-4*a*a*b*b/np.where(a*a+b*b>0,(a*a+b*b)**2,1)
    g[0,0]=-1
    G=np.fft.ifft2(g).real
    G=G/(-G[0,0])
    N=L*L
    z=G.ravel()[1:]
    mu=z.mean()
    V=((z-mu)**2).sum()
    cov=np.zeros((N,N))
    for i in range(N):
        r=np.ones(N)
        r[i]=0
        cov+=V/(N-2)*(np.diag(r)-np.outer(r,r)/(N-1))
    assert np.max(np.abs(cov-V*N/(N-1)*(np.eye(N)-1/N)))<1e-11
    w=np.zeros_like(G)
    w[:2,:2]=[[1,-1],[-1,1]]
    assert np.max(np.abs(np.fft.fft2(w)[g==0]))<1e-11
    assert abs(w.ravel()@cov@w.ravel()-4*V*N/(N-1))<1e-10
    print('L',L,'d/E[S^2]',format((1-np.exp(-1))**2*V*N/(N-1)/(1+mu)**2,'.7f'))
