"""Gaussian-integer verification of the collective field identities."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit_nambu import op, shift, plus, times, phase, dot, require, probe

zero=(0,0)
def add(t,u,z=0):
    for mask,b in u.items():
        t[mask]=plus(t.get(mask,zero),phase(b,z))

def bonds(i):
    for x,y in ((1,0),(-1,0),(0,1),(0,-1)):
        yield shift(i,x,y),0 if x else 2

def test(seed):
    # Q=2P with blocks [[1,+/-i],[-/+i,1]]. Entries are powers of i.
    Q={0:{0:0,1:1},1:{0:3,1:0},6:{6:0,9:3},9:{6:1,9:0}}
    # Use 4 sqrt(2) Delta as integer pair operators and 8 sqrt(2) F.
    state=dict(list(probe(seed).items())[::4])
    def terms(i):
        for j,b in Q[i].items():
            for k,t in bonds(j):
                for s in (0,1):
                    yield 2*k+1-s,2*j+s,(b+t+2*s)%4
    def F(psi,i,adj=False):
        out={}
        for a,b,z in terms(i):
            if adj:add(out,op(op(psi,b,True),a,True),-z)
            else:add(out,op(op(psi,a),b),z)
        return out
    def T(psi,i):
        res={}
        for a,b,z in terms(i):
            add(res.setdefault(a,{}),op(psi,b),z)
            add(res.setdefault(b,{}),op(psi,a),z+2)
        return res
    fs={i:F(state,i) for i in Q}
    lhs=zero
    weight=sum(dot(v,v)[0] for v in fs.values())
    require(weight>0)
    for i in Q:
        for j,b in bonds(i):
            for s in (0,1):
                z=dot(op(state,2*j+s),op(fs[i],2*i+1-s,True))
                lhs=plus(lhs,phase(z,b+2*s))
    require(times(lhs,-2)==(weight,0))
    vacuum={i:F({0:(1,0)},i,True) for i in Q}
    ts={i:T(state,i) for i in Q}
    for spin in (0,1):
        a={i:2*i+spin for i in Q}
        v={i:op(fs[i],a[i],True) for i in Q}
        va={i:F(op(state,a[i]),i,True) for i in Q}
        vec={i:{t:op(u,a[i],True) for t,u in ts[i].items()} for i in Q}
        for i in Q:
            for j in Q:
                # {v_i^dagger,v_j} by direct application to the state.
                actual=plus(dot(v[i],v[j]),dot(va[j],va[i]))
                g=dot(vacuum[j],vacuum[i])
                x,y=dot(op(state,a[j]),op(state,a[i]))
                prediction=plus(times(g,x),phase(times(g,y),1))
                if i==j:
                    prediction=plus(prediction,dot(fs[i],fs[i]))
                    for t in ts[i].values():prediction=plus(prediction,times(dot(t,t),-1))
                for t in vec[i].keys()&vec[j].keys():
                    prediction=plus(prediction,dot(vec[i][t],vec[j][t]))
                require(prediction==actual)

if __name__=="__main__":
    for seed in (36,57,84):test(seed)
    print("PASS complex rank-two projection, spin-averaged singlet factor and 96 anticommutator entries")
