"""Finite matrix check of the random reweighting, graph locality and deletion bound."""
import numpy as np
from scipy.linalg import expm
from threadpoolctl import threadpool_limits

def kron(xs):
    a=np.array([[1.]])
    for x in xs:a=np.kron(a,x)
    return a

with threadpool_limits(limits=1):
    x=np.array([[0.,1.],[1.,0.]])
    z=np.diag([1.,-1.])
    D=sum(.32*kron([z if j in (i,i+1) else np.eye(2) for j in range(5)])
          for i in range(4))
    v=[kron([x if j==i else np.eye(2) for j in range(5)]) for i in [0,2,4]]
    C=expm(.5*D)
    p=.05
    b=4
    delta=2
    for eta in (1.e-5, .001):
        q=np.expm1(eta*np.exp(.64))
        if eta<.0001:assert q<=p/(4*b*2**(delta+1))
        G={}
        W={}
        Z={}
        total=np.zeros_like(D)
        maxratio=0.
        for s in range(8):
            A=D.copy()
            for i in range(3):
                if (s>>i)&1:A+=eta*v[i]
            G[s]=C@expm(-A)@C
            W[s]=G[s]-sum(W[t] for t in range(s) if t&s==t)
            Z[s]=sum(W[t]*p**(-t.bit_count()) for t in range(s+1) if t&s==t)
            assert np.linalg.eigvalsh(Z[s])[0]>0
            total+=p**s.bit_count()*(1-p)**(3-s.bit_count())*Z[s]
            for i in range(3):
                if s&(1<<i):
                    ratio=Z[s]@np.linalg.inv(Z[s^(1<<i)])
                    maxratio=max(maxratio,np.linalg.norm(ratio-np.eye(32),ord=2))
        assert np.linalg.norm(total-G[7])<1e-11
        assert np.linalg.norm(Z[5]-Z[1]@Z[4])<1e-10
        assert maxratio<.5
        print("field",eta,"maximum ratio deviation %.6f"%maxratio)
    print("mixture, disconnected component and positivity checks passed")
