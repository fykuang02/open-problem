"""Infrared factorization with noncommuting internal hybridization and recoil."""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
from itertools import product
from math import factorial
import numpy as np
from scipy.sparse import coo_matrix, diags, kron, eye
from scipy.sparse.linalg import eigsh
from scipy.integrate import quad

h = np.array([[.4, -.17, 0.], [-.17, .1, -.23], [0., -.23, -.12]])
G = np.array([[.35,.03,.01],[.03,.65,.08],[.01,.08,1.]])
invm = 1/np.array([1.5, 2.5, 3.5])
assert np.linalg.norm(h@G-G@h)>.01
def run(cap, q, channel=2):
    states = list(product(range(cap+1), repeat=4))
    indices = {s:i for i,s in enumerate(states)}
    d = len(states)
    k = np.array([.9,-.9,q,-q])
    W = np.abs(k)*np.sqrt(1+k*k/4)
    # Opposite hard cells plus two test cells of shrinking phase volume.
    f = np.sqrt(k*k/(2*W)*np.array([.11,.11,.55*q**3,.55*q**3]))
    mom = np.array(states)@k
    nums = np.sum(np.array(states)[:,2:],axis=1)
    H = (kron(eye(d),h)+kron(diags(np.array(states)@W),eye(3))
         +kron(diags(mom**2/2),diags(invm)))
    row,col,val = [],[],[]
    for s in states:
        for j in range(4):
            if s[j]<cap:
                t = list(s)
                t[j]+=1
                row.append(indices[tuple(t)])
                col.append(indices[s])
                val.append(f[j]*np.sqrt(t[j]))
    V = coo_matrix((val,(row,col)),shape=(d,d))
    H = (H+kron(V+V.T,G)).tocsr()
    e,vec = eigsh(H,k=1,which="SA",tol=1.e-14,
                  v0=np.random.default_rng(15729).normal(size=d*3))
    v = vec[:,0]
    assert np.linalg.norm(H@v-e[0]*v)<1.e-11
    v = v.reshape(d,3)
    gamma = np.vdot(v,v@G)
    pred = np.sum((gamma*f[2:]/W[2:])**2)
    w = v[:,channel]**2
    p = w.sum()
    ratios = [w[nums==j].sum()*factorial(j)/(p*pred**j) for j in (1,2,3)]
    return np.array([e[0],p,gamma,*ratios])

for q in (.2,.08,.03,.0125):
    x = run(5,q)
    print("soft k %.4f E %.8f trimer %.6f gamma %.6f probability ratios" %
          (q,*x[:3])," ".join("%.6f"%z for z in x[3:]))
assert max(abs(x[3:]-1))<.025
y = run(6,.0125)
assert max(abs(x-y))<.0003
print("cap test pass")
# Independent radial cell normalization in d=3, n=m=c=gamma=1.
for K in (.3,.1,.03):
    num = quad(lambda q:q/(4*np.pi**2*(1+q*q/4)**1.5),0,K)[0]
    print("radial cutoff %.2f number ratio %.7f"%(K,num*8*np.pi**2/K**2))
assert abs(num*8*np.pi**2/K**2-1)<.001

# Negative control proposed in the review. No trimer entry in the vertex.
G[2,:]=0
G[:,2]=0
assert np.all(G[2,:]==0) and np.all(G[:,2]==0)
for q in (.03,.01,.003):
    for j,name in enumerate(['atom','dimer','trimer']):
        res=run(4,q,j)
        print("zero trimer vertex q=%.3f %s weight %.6f gamma %.6f one-phonon ratio %.6f"%(q,name,*res[1:4]))
        assert min(res[1:3])>0
        if q==.003:
            assert abs(res[3]-1)<.08
