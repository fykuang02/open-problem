"""Build the hard-ball metric and stress network and test them directly."""
from fractions import Fraction as Q
from random import Random
from math import pi, sin, isclose
from itertools import combinations
from heapq import heappush,heappop
def trial(alpha,n):
    rand=Random(42+n)
    levels=[j for j in range(1,n+1) if int(alpha*j)>int(alpha*(j-1))]
    L=2**n
    S=2**len(levels)
    D=2**levels[0]
    marks={i:1<<k for k,j in enumerate(levels) for i in range(2**(j-1),L,2**j)}
    cuts=sorted(marks)
    ks=[2*((cuts[(i+1)%len(cuts)]-x)%L) for i,x in enumerate(cuts)]
    assert max(ks)==2*D and min(ks)>=D
    F=[1.0]*len(ks)
    for _ in range(28):
        F=[(k+(F[i-1]+F[(i+1)%len(ks)])/6)/(k-1/3)
           for i,k in enumerate(ks)]
    # vertices are (tag, sheet, location); a sphere radius is 4 to 6 units of 1/10
    adj={}; rad={}; forces={}; ends={}; segments={}
    def link(x,y,w):
        adj.setdefault(x,{})[y]=w
        adj.setdefault(y,{})[x]=w
    for s in range(S):
        for c in range(L):
            r=rand.randrange(4,7)
            for i,h in enumerate((r,10-r)):
                u=(1,s,2*c+i)
                rad[u]=h
                x=(c+i)%L
                b=(0,s&~marks.get(x,0),x)
                link(u,b,h)
            link((1,s,2*c),(1,s,2*c+1),10)
        for i,x in enumerate(cuts):
            seg=[(1,s,(2*x+j)%(2*L)) for j in range(ks[i])]
            a=(2*F[i]-F[i-1])/6
            b=(2*F[i]-F[(i+1)%len(ks)])/6
            assert isclose((ks[i]-1)*F[i]+a+b,ks[i])
            ends[seg[0]]=a; ends[seg[-1]]=b
            for u,v in zip(seg,seg[1:]):
                forces[tuple(sorted((u,v)))]=F[i]
            segments[s,i]=seg
    for x in adj:
        if x[0]==0 and len(adj[x])==4:
            for u,v in combinations(sorted(adj[x]),2):
                forces[u,v]=ends[u]+ends[v]
    for u in ends:
        assert isclose(sum(ends[u]+ends[v] for v in adj[next(w for w in adj[u] if not w[0])] if v!=u),
                       next(f for (i,j),f in forces.items() if u in (i,j) and (j if i==u else i) not in ends))
    assert min(forces.values())>=1/6-1e-12
    # Use short-range Dijkstra distances, independently of the list of active pairs.
    smallest=1000; contacts=set()
    for u in rad:
        todo=[(0,u)]; seen=set()
        while todo:
            x,v=heappop(todo)
            if v in seen: continue
            seen.add(v)
            if v in rad and u<v:
                h=x-rad[u]-rad[v]
                assert h>=0
                if h==0:contacts.add((u,v))
                else:smallest=min(smallest,h)
            for w,dx in adj[v].items():
                if x+dx<=30:heappush(todo,(x+dx,w))
    assert smallest>=8 and contacts==set(forces)
    trial=segments[0,ks.index(2*D)]
    vec={u:sin(pi*j/(2*D-1)) for j,u in enumerate(trial)}
    rq=sum((vec.get(u,0)-vec.get(v,0))**2 for u,v in contacts)/sum(z*z for z in vec.values())
    # Signs at junctions are immaterial because the test vector vanishes there.
    assert isclose(rq,4*sin(pi/(2*(2*D-1)))**2)
    print(alpha,n,len(rad),len(contacts),smallest/10,round(min(forces.values()),6),round(rq,7))

print("d-1 n particles contacts min_gap min_scaled_force trial_Rayleigh")
for a in (Q(1,4),Q(2,5),Q(1,2),Q(3,4)):
    trial(a,6)

def independent_control():
    # d=3/2, n=3. Two junctions and four segments with k=8 each.
    # Use distinct rational totals ordered by size, and verify all endpoint
    # constraints at the first compression threshold.
    rand=Random(3569)
    k=8
    rods=[[Q(rand.randrange(8000,12001),10000) for _ in range(k)] for _ in range(4)]
    lengths=sorted(map(sum,rods), reverse=True)
    assert all(x>y for x,y in zip(lengths,lengths[1:]))
    lam=(lengths[0]+lengths[1])/(2*k)
    y=[(lam*k-d)/2 for d in lengths]
    assert min(y)>-Q(2,5)
    contacts=[(i,j) for i,j in combinations(range(4),2) if y[i]+y[j]==0]
    assert contacts==[(0,1)]
    assert all(y[i]+y[j]>=0 for i,j in combinations(range(4),2))
    assert all(2*u+d==lam*k for u,d in zip(y,lengths))
    # Translate either of the two shorter chains until one more contact.
    for h in (2,3):
        step=(y[0]+y[h])/2
        for delta in (-step,step):
            moved=y[:]
            moved[h]+=delta
            assert min(moved)>-Q(2,5)
            assert all(moved[i]+moved[j]>=0 for i,j in combinations(range(4),2))
    print("Four-segment check, rational inputs, descending diameter sums",*lengths)
    print("first scale",lam,"contacts at each end",contacts,"movable segments",2)

independent_control()
