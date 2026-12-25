"""Open-chain commutator decomposition and range tests at J=1."""
import numpy as np
from functools import reduce

def A(f,b,r,s):
    return f[r+s]*(b[r]+b[s])+f[r]*(b[r+s]-b[s])

def dense(L,k):
    I = np.eye(2)
    paulis = [np.array([[0.,1.],[1.,0.]]),np.array([[0.,-1j],[1j,0.]]),
              np.diag([1.,-1.])]
    S = [[reduce(np.kron,[I]*i+[p/2]+[I]*(L-1-i)) for p in paulis] for i in range(L)]
    def dot(i,j):
        return sum(a@b for a,b in zip(S[i],S[j]))
    def cross(i,j):
        return S[i][0]@S[j][1]-S[i][1]@S[j][0]
    f,b,y = kernels(k,L)
    H = sum(f[j-i]*dot(i,j) for i in range(L) for j in range(i+1,L))
    for kernel in [b,y]:
        Q = sum(kernel[j-i]*cross(i,j) for i in range(L) for j in range(i+1,L))
        edge = sum(f[j-i]*kernel[j-i]*(S[i][2]-S[j][2])/2
                   for i in range(L) for j in range(i+1,L))
        force = 1j*(H@Q-Q@H)-edge
        calc,variance = 0.,0.
        for i in range(L):
            for j in range(i+1,L):
                for l in range(j+1,L):
                    r,s = j-i,l-j
                    x,z = A(f,kernel,r,s),-A(f,kernel,s,r)
                    calc += x*S[i][2]@dot(j,l)+z*S[l][2]@dot(i,j)-(x+z)*S[j][2]@dot(i,l)
                    variance += (x*x+z*z+(x+z)**2)/32.
        assert np.max(abs(calc-force)) < 2.e-12
        assert abs(np.vdot(force,force).real/2**L-variance)<1.e-12
        assert (variance < 1.e-18)==(kernel is y)
    print("dense L",L,"edge, force and norm passed")

def kernels(k,n):
    r = np.arange(n+1)
    r[0] = 1
    f = (np.sinh(k)/np.sinh(k*r))**2
    return f,r*f,np.tanh(k)/np.tanh(k*r)

def survey(k,R):
    # Include pairs through the given r+s cutoff for this diagnostic.
    n = 16*R+int(12/k)
    f,b,y = kernels(k,n)
    q = y*np.exp(-np.maximum(np.arange(n+1)-1/k,0.)/R)
    total = 0.
    for t in range(2,n+1):
        r = np.arange(1,t)
        s = t-r
        a = A(f,q,r,s)
        total += np.sum(2*a*a+(a-a[::-1])**2)/32.
    dist = np.sum((b[1:]-q[1:])**2)/8
    limit = np.tanh(k)**2*np.sum(b[1:]**2)/16
    print("k %.4f R %d force2 R/limit %.7f distance2/(k+k2 R) %.7f" %
          (k,R,total*R/limit,dist/(k+k**2*R)))

dense(6,.4)
for k in [.25,.125,.0625]:
    for kr in [2,4,8]:
        survey(k,int(kr/k))
