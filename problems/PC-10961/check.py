"""Deterministic real Taylor propagation in the blocked basis (NumPy/SciPy)."""
from math import factorial, exp, sqrt
import numpy as np
from scipy.sparse import csr_matrix

def problem(L, h):
    # Alternating initial state starts with 1. Columns and rows are allowed bit strings.
    u,v = np.array([0],np.int32),np.array([0,1],np.int32)
    for j in range(1,L):
        u,v = v,np.concatenate((v,u+(1<<j)))
    init = sum(1<<j for j in range(0,L,2))
    rows,cols,weights = [],[],[]
    def z(k,w):
        if 0<=k<L:
            return 2*((w>>k)&1)-1
        return 1-2*(k%2)
    for j in range(L):
        w = np.flatnonzero(v & (1<<j)).astype(np.int32)
        b = np.searchsorted(v,v[w]^(1<<j)).astype(np.int32)
        assert np.array_equal(v[b],v[w]^(1<<j))
        t = 1+h*(z(j-2,v[w])+z(j+2,v[w]))
        rows.extend((w,b))
        cols.extend((b,w))
        weights.extend((t,-t))
    m = len(v)
    K = csr_matrix((np.concatenate(weights),(np.concatenate(rows),np.concatenate(cols))),
                   shape=(m,m))
    assert K.nnz==sum(len(i) for i in rows)
    assert np.max(np.diff(K.indptr))<=L
    x = np.zeros(m)
    x[np.searchsorted(v,init)] = 1.
    a = L//2
    return K,x,z(a,v)*z(a+1,v)

def compute(L,h,count,record):
    K,x,obs = problem(L,h)
    d = L//2+1
    print("L",L,"h",h,"states",len(x))
    print("time  center_ZZ   bulk_radius")
    for i in range(1,count+1):
        term = x
        y = x.copy()
        mid = not h and i in {5,10,15,19}
        if mid:
            half = x.copy()
        for k in range(1,47):
            term = (K@term)/(4*k)
            y += term
            if mid:
                half += (0.5**k)*term
        if mid:
            t = i/4-0.125
            radius = 2*t**d/factorial(d)*(1+t/(d+1))
            print("%.3f % .7f %.7f" % (t,np.sum(half*half*obs),radius+2.e-7))
        x = y
        assert abs(np.sum(x*x)-1.)<1.e-9
        t = i/4
        if i in record:
            if h:
                a = 2*sqrt(2)*1.04*t
                j = (L//2+1)//2+1
                radius = 2*a**j/factorial(j)
            else:
                radius = 2*t**d/factorial(d)*(1+t/(d+1))
            print("%.2f % .7f %.7f" % (t,np.sum(x*x*obs),radius+2.e-7))

def curvature():
    from functools import reduce
    I = np.eye(2,dtype=int)
    X,Z,P = np.array([[0,1],[1,0]]),np.diag([-1,1]),np.diag([1,0])
    A = reduce(np.kron,[I,I,Z,Z,I,I])
    H = sum(reduce(np.kron,[I]*j+[P,X,P]+[I]*(3-j)) for j in range(4))
    C = H@A-A@H
    B = H@C-C@H
    assert np.max(np.sum(abs(B),axis=1))==10
    print("curvature row bound",10)

curvature()
compute(27,0.,19,set(range(1,20)))
compute(23,-.02,2,{1,2})
print("departure bound at .08",round(.02*(8*.08+16*.08**2+16*(exp(.08)-1-.08)),7))
print("Taylor remainder per step",format(7.1**47/factorial(47),".3g"))
