from itertools import permutations
from math import factorial as f, comb, sqrt
from collections import defaultdict
def test(m):
    P=list(permutations(range(m)))
    def sign(p):return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
    coeff=defaultdict(int)
    for a in P:
        for b in P:
            coeff[tuple(sorted(i+j for i,j in zip(a,b)))]+=sign(a)*sign(b)
    norm=0
    state={}
    occ=defaultdict(float)
    for z,c in coeff.items():
        if not c:continue
        k=tuple(z.count(i) for i in range(2*m+3))
        mult=1
        for x in k:mult*=f(x)
        for i in z:mult*=f(i)
        state[k]=c*sqrt(mult)
        norm+=c*c*mult
        for i in z:occ[i]+=c*c*mult
    for j in range(2*m):
        out=defaultdict(float)
        for k,c in state.items():
            w=list(k)
            w[j]+=1
            for a in range(len(k)):
                if not w[a]:continue
                for b in range(len(k)):
                    if w[b]<=int(a==b):continue
                    t=w.copy()
                    t[a]-=1
                    t[b]-=1
                    out[a+b,tuple(t)]+=c*sqrt(w[j]*w[a]*(w[b]-int(a==b))*comb(a+b,a)/2**(a+b+1))
        direct=sum(v*v for v in out.values())/(2*norm)
        pred=sum(occ[i]*comb(i+j,j)/2**(i+j) for i in occ)/norm
        assert abs(direct-pred)<1e-11
    print('bath particles',m,'insertions',2*m,'all contact tests passed')
for m in range(2,6): test(m)
