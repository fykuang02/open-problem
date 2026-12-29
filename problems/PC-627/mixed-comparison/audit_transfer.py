from fractions import Fraction as F
import itertools as it
import numpy as np
from pathlib import Path

# Compare with reported quantities extracted from the original run in memory.
src=Path(__file__).with_name("check_spatial.py").read_text(encoding="utf8")
published={}
exec(src.replace('return len(projected)','return base, m, projected'),published)

def compare(J):
    X=np.array(list(it.product([-1,1],repeat=4)),dtype=object)
    S=X.sum(axis=1)
    # Assign transverse interactions to destination planes. Single positive-oriented
    # edges and their parallel copies carry equal weights on the short axes.
    I=J[1]*(X[:,0]*X[:,1]+X[:,2]*X[:,3])+J[2]*(X[:,0]*X[:,2]+X[:,1]*X[:,3])
    T=2**(I[None,:]+2*(J[1]+J[2])+J[0]*(4+X @ X.T)//2)
    powers=[np.identity(16,dtype=object)]
    for i in range(24): powers.append(powers[-1] @ T)
    Z=powers[24].trace()
    # Mark edge entering z by its own matrix. Products below have disjoint marks.
    def E(z, j=None):
        if j is None:
            A=4*I[None,:]
            B=J[0]*(X @ X.T)
        else:
            A=2*X[:,j]*(J[1]*X[:,j^1]+J[2]*X[:,j^2])
            B=J[0]*X[:,j,None]*X[None,:,j]
        return [(z%24, T*(A+B)),((z+1)%24,T*B)]
    def L(z): return [(z%24,T*S)]
    def A(z): return L(z-1)+L(z)+L(z+1)
    def D(z): return E(z-1)+E(z)+E(z+1)
    def indiv(z,j):return [(z,T*X[:,j])]
    def moment(*tags):
        accum=0
        for term in it.product(*tags):
            ix=0
            out=powers[0]
            for z,M in sorted(term,key=lambda p:p[0]):
                if not (z>=ix): raise ArithmeticError("transfer test at source line 40")
                out=out @ powers[z-ix] @ M
                ix=z+1
            accum+=(out @ powers[24-ix]).trace()
        return F(accum,Z)
    base,ref,pr=published['torus'](J)
    tags=[D(0),D(6),A(5),A(10),A(1),A(-4)]
    select=[1,2,3,12,48,60,13,36,24,20,40]
    for n in select:
        if not (moment(*(t for i,t in enumerate(tags) if n&(1<<i)))==ref[n]): raise ArithmeticError("transfer test at source line 49")
    for n in [1,6,7]:
        if not (moment(*(t for i,t in enumerate((E(0,0),indiv(5,1),indiv(10,2))) if n&(1<<i)))==base[n]): raise ArithmeticError("transfer test at source line 51")
    for z in range(4,9):
        if not (moment(E(0,0),E(z))-moment(E(0,0))*moment(E(z))==pr[z]): raise ArithmeticError("transfer test at source line 53")
    print('exact transfer comparison',J,'passed',len(select)+3+len(pr),'quantities')

for J in [(1,2,3),(2,1,1)]:compare(J)
