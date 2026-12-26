"""Exact Taylor check, including all states reached in two or fewer hops."""
from collections import defaultdict
from fractions import Fraction as F
def run(L,full):
    m,c,g=2,3,2
    N=L*L
    even=[(i//L+i%L)%2==0 for i in range(N)]
    edges=[]
    for i in range(N):
        y,x=divmod(i,L)
        edges.extend([(i,L*y+(x+1)%L,1),(i,(i+L)%N,(-1)**y)])
    base=(tuple(map(int,even)),tuple(int(even[i] and k%2==0) for k,(i,j,_) in enumerate(edges)))
    def mv(state):
        occ,flux=state
        for k,(i,j,s) in enumerate(edges):
            step=occ[j]-occ[i]
            if not step or not (-(int(full))<=flux[k]+step<=1):continue
            B,E=list(occ),list(flux)
            E[k]+=step
            B[i]+=step
            B[j]-=step
            yield (tuple(B),tuple(E)),g*s
    def cost(state):
        return -2*m*q(state)+2*c*state[1].count(-1)
    def q(state):return sum(1-o for o,e in zip(state[0],even) if e)
    def leak(state):return state[1].count(-1)
    a=dict(mv(base))
    b=defaultdict(int)
    for s,v in a.items():
        b[s]+=cost(s)*v
        for t,w in mv(s):b[t]+=w*v
    c3={s:cost(s)*b[s]+sum(w*b[t] for t,w in mv(s)) for s in a}
    assert len(a)==(3+int(full))*N//2
    for obs in (q,leak):
        k2=sum(obs(s)*v*v for s,v in a.items())
        k4=F(sum(obs(s)*v*v for s,v in b.items()),4)-F(sum(obs(s)*v*c3[s] for s,v in a.items()),3)
        vals=(F(2*k2,N),F(2*k4,N))
        gaps=([-2*m]*3 if obs is q else [])+([2*c-2*m] if full else [])
        target=(len(gaps)*g*g,-sum((F(g*g*d*d,12)+F((5+2*int(full))*g**4,3) for d in gaps),F(0)))
        assert vals==target
        if obs is leak and full:
            K=N//2
            pairs=sum(v*v for s,v in b.items() if obs(s)==2)
            log4=-k4+F(pairs,4)-F(k2*k2,2)
            assert log4/K==F(g*g*(2*c-2*m)**2,12)+F(11*g**4,6)
            print('log survival coefficient per even site',str(log4/K))
        print(L,'full' if full else 'restricted',obs.__name__,*map(str,vals))
for L in (4,6):
    for full in (True,False):run(L,full)
from math import exp,log
x=2*.05*exp(.05)
u=32*(exp(x)-1-x)
assert u/(1-u)<.5
print('polymer ratio bound at chosen radius %.8f'%(u/(1-u)))
