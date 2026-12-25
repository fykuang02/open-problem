"""Reduced time scales, no extrapolation of the published example."""
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from math import factorial
gamma=.7
J=.3
g=2.
tmax=1.
for n in [5,12,24,48,96]:
    # The two edges have fixed potentials. The alternating interior provides a check.
    e=np.array([.7*(-1)**a for a in range(n)])
    e[-1]=-.55
    H=np.diag(e)+J*(np.eye(n,k=1)+np.eye(n,k=-1))
    A=-1j*H
    A[-1,-1]-=gamma/2
    B=np.zeros((n+1,n+1),complex)
    B[:n,:n]=A
    B[-1,:n]=B[:n,-1]=-1j*g/np.sqrt(n)
    t=.43
    # Sum over both end legs and the full central amplitude via a triangular lift.
    L=np.zeros((3*n+1,3*n+1),complex)
    L[:n,:n]=L[-n:,-n:]=A
    L[n:2*n+1,n:2*n+1]=B
    L[2*n,:n]=1
    L[-n:,2*n]=1
    K=expm(B*t)[n-1,0]
    via=expm(A*t)[-1,0]-g*g/n*expm(L*t)[-1,0]
    assert abs(via-K)<2e-12
    # Zeroth renewal term, hence a lower bound to the open population.
    def rhs(s,y):
        return np.r_[B@y[:-1],gamma*np.exp(-gamma*(tmax-s))*abs(y[n-1])**2]
    y=np.zeros(n+2,complex);y[0]=1
    sol=solve_ivp(rhs,(0,tmax),y,rtol=2e-11,atol=1e-13,method='DOP853')
    assert sol.success
    print('N',n,'scaled amplitude %.8f'%(n*abs(K)),'scaled first term %.8f'%(n*n*sol.y[-1,-1].real))
    if n==5:
        m=n+1
        R=np.zeros((m*m+1,m*m+1),complex)
        R[1:,1:]=np.kron(B,np.eye(m))+np.kron(np.eye(m),B.conj())
        R[0,0]=-gamma;R[1,0]=gamma
        index=1+(n-1)*(m+1)
        R[0,index]=gamma
        z=expm(tmax*R)[:,0]
        assert abs(z[0]+np.trace(z[1:].reshape(m,m))-1)<1e-12
        assert z[index].real>=sol.y[-1,-1].real-1e-12
        print('open %.9f first %.9f'%(z[index].real,sol.y[-1,-1].real))
