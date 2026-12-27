"""Independent dense test of every-bit posterior log score, without compiling fast loops."""
import numpy as np
import runpy
from itertools import product
m=runpy.run_path("critical.py")
rng=np.random.default_rng(2301078)
L=3
T=4
D=1<<L
gs=m['gates'](rng,T*(L-1))
measure=np.array([[1,1,1],[0,0,0],[0,0,0],[0,1,0],[0,1,0],[1,1,1],[0,0,0],[1,0,1]],bool)
rand=rng.random(measure.shape)
# Explicitly average over hidden phase histories, retaining posterior weights.
def predict(hidden_left,hidden_right,forced):
    phases=list(product((0,1),repeat=hidden_left+hidden_right))
    out=[]
    for choices in product(phases,repeat=T):
        rho=np.eye(D,dtype=complex)/D
        trace=[]
        for layer in range(2*T):
            u=np.kron(np.eye(2),gs[layer]) if layer%2==0 else np.kron(gs[layer],np.eye(2))
            rho=u@rho@u.conj().T
            for j in np.flatnonzero(measure[layer]):
                mask=(np.arange(D)>>j)&1
                pred=np.dot(mask,rho.diagonal().real)
                trace.append([rho.trace().real-pred,pred])
                if len(forced)<len(trace):break
                proj=mask==forced[len(trace)-1]
                rho=rho*proj[:,None]*proj
            if len(forced)<len(trace):break
            if layer%2:
                phase=np.ones(D)
                x=iter(choices[layer//2])
                for flag,j in [(hidden_left,0),(hidden_right,L-1)]:
                    if flag and next(x):phase*=1-2*((np.arange(D)>>j)&1)
                rho*=phase[:,None]*phase
        out.append(trace[-1])
    w=np.mean(out,axis=0)
    return w/w.sum()
score=np.zeros(2)
forced=[]
for layer,j in zip(*np.nonzero(measure)):
    a,b,c,d=[predict(x,y,forced) for x,y in product([0,1],repeat=2)]
    use=a>1e-13
    score[layer//T]+=np.sum(a[use]*np.log((a[use]*d[use])/(b[use]*c[use])))
    forced.append(int(rand[layer,j]<a[1]))
direct=score*L/(2*np.pi*T)
fast=m["run"](L,T,gs,measure,rand)
assert np.linalg.norm(direct)>1e-9 and np.max(abs(direct-fast))<1e-11
print("explicit phase histories",direct)
print("density filters",fast)

