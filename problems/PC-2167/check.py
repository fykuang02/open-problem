"""Finite-matrix diagnostics. NumPy required."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np
from itertools import combinations

def spins(sizes):
    d = int(np.prod([s+1 for s in sizes]))
    out = []
    left = 1
    for s in sizes:
        right = d//(left*(s+1))
        p = np.arange(s)
        m = np.diag(np.sqrt((s-p)*(p+1)), -1)
        out.append(np.stack([np.kron(np.eye(left), np.kron(a, np.eye(right)))
                             for a in ((m+m.T)/2, (m.T-m)/(2j), np.diag(s/2-np.arange(s+1)))]))
        left *= s+1
    return np.array(out)

def cross(a,b):
    return np.stack([a[i-2]@b[i-1] - a[i-1]@b[i-2] for i in range(3)])

def lattice(n):
    s = spins([1]*n)
    q,h = 0*s[0],0*s[0,0]
    for i,j in combinations(range(n),2):
        a=np.pi*(i-j)/n
        q += cross(s[i],s[j])/np.tan(a)
        h += sum(x@y for x,y in zip(s[i],s[j]))/np.sin(a)**2
    return s.sum(0), q, h

def auxiliary(n, runs):
    s = spins(runs)
    cen = np.cumsum(runs)-np.array(runs)/2 + 2*np.arange(len(runs))-n/2
    q = sum(c*a for c,a in zip(cen,s))
    for i,j in combinations(range(len(s)),2):
        q += 1j*cross(s[i],s[j])
    e = n*(n*n-1)/24 - sum(m*(n-m) for m in
                              (np.cumsum(runs)[:-1]+2*np.arange(len(runs)-1)+1))
    return s.sum(0),q,e

def intertwin(a,b,v):
    # Extend the cyclic vector using matching Gram operations on both sides.
    d = a.shape[1]
    w = [np.eye(d)[:,0]]
    u = [v]
    for x,y in zip(w,u):
        for k,l in zip(a,b):
            z,t=k@x,l@y
            for p,q in zip(w,u):
                f=p.conj()@z
                z,t=z-f*p,t-f*q
            norm=np.linalg.norm(z)
            if norm>1e-8:
                w.append(z/norm)
                u.append(t/norm)
        if len(w)==d:
            break
    assert len(w)==d
    f=np.array(u).T @ np.array(w).conj()
    assert np.linalg.norm(b@f-f@a)<1e-9
    p,g,h=np.linalg.svd(f, full_matrices=False)
    return f,p@h,g

for runs in [[1,1],[3,3],[1,1,1],[2,1,1],[1,2,1],[0,2,1]]:
    n=sum(runs)+2*(len(runs)-1)
    s,q,h=lattice(n)
    a,b,e=auxiliary(n,runs)
    inds=np.flatnonzero(np.diag(s[2]).real==sum(runs)/2)
    mat=np.vstack([s[0]+1j*s[1],q[0]+1j*q[1],
                   q[2]-b[2,0,0]*np.eye(2**n),h-e*np.eye(2**n)])[:,inds]
    _,sv,v=np.linalg.svd(mat,full_matrices=False)
    assert sv[-1]<1e-10 and sv[-2]>1e-8
    y=np.zeros(2**n,complex)
    y[inds]=v[-1].conj()
    f,u,g=intertwin(np.vstack([a,b]),np.vstack([s,q]),y)
    r,w,_=intertwin(np.vstack([a,b.conj().transpose(0,2,1)]),np.vstack([s,q]),y)
    er=max(np.linalg.norm(u-w),np.linalg.norm(r.conj().T@f-np.eye(len(g))),
           np.linalg.norm(s@u-u@a),np.linalg.norm(h@u-e*u))
    print("runs",runs,"cond(F) %.6f, max residual < 1e-9" % (max(g)/min(g)))
    assert er<1e-9 and max(g)/min(g)>1.01
    if len(runs)==2:
        r=runs[0]
        pred=np.sqrt(np.prod([(r+2+j)/(r+2-j) for j in range(1,r+1)]))
        assert abs(pred-max(g)/min(g))<1e-10
