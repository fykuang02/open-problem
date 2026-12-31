"""Exact checks of wired-hit comparison and conditional boundary influence."""
from fractions import Fraction as Q

def partitions(s):
    if not s:
        yield ()
        return
    v=s[0]
    for p in partitions(s[1:]):
        yield ((v,),)+p
        for j in range(len(p)):
            yield p[:j]+((v,)+p[j],)+p[j+1:]

# The first three edges are interior probes.
edges=[(0,1),(1,2),(2,0),(0,3),(1,4),(1,5),(2,5),(3,4)]
S=(3,4,5)
ps=list(partitions(S))
assert len(ps)==5

def classes(mask,pi):
    c=list(range(6))
    for i,(a,b) in enumerate(edges):
        if mask>>i&1:
            a,b=c[a],c[b]
            c=[a if v==b else v for v in c]
    for part in pi:
        labels={c[x] for x in part}
        c=[min(labels) if v in labels else v for v in c]
    return c

def test(q,v):
    dist={}
    hits={}
    for pi in ps:
        mass=[Q(0)]*8
        arm=[[Q(0)]*8 for _ in range(3)]
        for x in range(1<<len(edges)):
            c=classes(x,pi)
            w=q**len(set(c))
            for i,z in enumerate(v):
                if x>>i&1:
                    w*=z
            mass[x%8]+=w
            for i in range(3):
                if c[i] in {c[a] for a in S}:
                    arm[i][x%8]+=w
        dist[pi]=[z/sum(mass) for z in mass]
        hits[pi]=[[z/sum(mass) for z in row] for row in arm]
    checks=0
    for k in range(3):
        for h in range(1<<k):
            subset=[x for x in range(8) if x%(1<<k)==h]
            def avg(y,p):
                return sum(y[x] for x in subset)/sum(dist[p][x] for x in subset)
            probs=[avg([z*((x>>k)&1) for x,z in enumerate(dist[p])],p) for p in ps]
            miss=avg(hits[(S,)][k],(S,))
            assert all(miss<=avg(hits[p][k],p) for p in ps)
            assert max(probs)-min(probs)<=v[k]/(1+v[k])*(1/q-1)*miss
            checks+=1
    for p in ps:
        for r in ps:
            tv=sum(abs(x-y) for x,y in zip(dist[p],dist[r]))/2
            bound=sum(v[i]/(1+v[i])*(1/q-1)*sum(hits[r][i]) for i in range(3))
            assert tv<=bound
    return checks

cases=0
for q in [Q(1,4),Q(2,3),Q(9,10)]:
    for z in [Q(1,2),Q(3,2)]:
        cases+=test(q,[z,q/z]*4)
print("checked",cases,"conditioned comparisons and",6*len(ps)**2,"three-edge TV bounds")
