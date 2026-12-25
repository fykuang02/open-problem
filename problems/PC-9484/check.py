"""Finite Trotter checks of the strict moment-minor mechanism."""
from itertools import product, combinations
import numpy as np
m=6
b=.95
G=1.2
h=.42
s=np.array(list(product([-1.,1.],repeat=m)))
flips=np.sum(s!=np.roll(s,1,axis=1),axis=1)
w=np.tanh(b*G/m)**flips*np.exp(b*h*np.mean(s,axis=1))
for J in [1.4,-1.4]:
    T=np.sqrt(np.outer(w,w))*np.exp((b*J/m)*(s@s.T))
    e,u=np.linalg.eigh(T)
    assert min(abs(e))>1e-10
    a=(u.T@(s[:,0]*u[:,-1]))**2
    q=(e/e[-1])**2
    assert abs(sum(a)-1)<1e-12
    def C(r):
        return sum(a*q**r)
    # Distances in units of two physical sites.
    for p,v in [([0,1],[1,2]),([0,2],[1,2]),([0,1,2],[1,2,3])]:
        n=len(p)
        A=np.array([[C(i+j) for j in v] for i in p])
        # Cauchy-Binet, retaining all triples.
        idx = np.array(list(combinations(range(len(q)),n)))
        U=q[idx,None]**np.array(p)
        V=q[idx,None]**np.array(v)
        terms=np.prod(a[idx],axis=1)*np.linalg.det(U)*np.linalg.det(V)
        assert min(terms)>-1e-22
        d=np.linalg.det(A)
        assert d>0 and abs(d-sum(terms))<2e-15
        print("J",J,"offsets",p,v,"minor %.4e"%d)
