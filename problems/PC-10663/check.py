import numpy as np
rng=np.random.default_rng(10663)
for d in (6,12,24):
    Q=np.linalg.qr(np.column_stack([np.ones(d),rng.normal(size=(d,d-1))]))[0][:,1:]
    R=Q.T@Q[np.arange(d)^1]
    for sample in range(9):
        A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
        U=np.linalg.qr(A)[0]
        S=Q.T@(abs(U@U.T)**2 if sample else np.ones((d,d))/d)@Q
        a,V=np.linalg.eigh(S)
        a[abs(a)<1e-12]=0
        k=sum(a<0)
        J=(V*np.where(a<0,-1.,1.))@V.T
        D=(V*np.sqrt(abs(a)))@V.T
        H=D@R@D
        M=H@J
        w=np.linalg.eigvals(M)
        r=max(abs(w))
        assert r<1 and sum(abs(w.imag)>1e-8)<=2*k
        e,B=np.linalg.eigh(H)
        H0=(B*np.clip(e,-r,r))@B.T
        F=S@R
        assert np.linalg.norm(F@F-D@J@M@D@R)<1e-10
        for x in np.linspace(-1.1,1.1,60):
            p=sum(np.linalg.eigvalsh(H-x*J)>0)
            c=sum((abs(w.imag)<1e-8)&(w.real<x))
            assert 0<=c-(d-1-k-p)<=2*k and abs(c-sum(np.clip(e,-r,r)<x))<=2*k
        for z in (1+r)*np.exp(1j*np.arange(12))/2:
            T=(z*np.eye(d-1)-M)@np.linalg.inv(z*np.eye(d-1)-H0)
            assert abs(np.linalg.slogdet(T)[1])<=8*k*np.log(4/(1-r))+1e-8
    print(d,"directed bonds, 9 checks passed")
