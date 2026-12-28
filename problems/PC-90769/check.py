"""Finite checks of the block kernel and exchange calculation. No external packages."""
from itertools import product, combinations
from math import exp, fsum
from collections import Counter

def reserve():
    counts = Counter(sum(s*w for s,w in zip(signs,[1,2,2,4,7]))
                     for signs in product([-1,1],repeat=5))
    q = max(counts.values())/32
    u=0.5
    eta=(1+exp(-u*u/2))/2
    cases=0
    for k in range(1,6):
        weights=list(range(1,k+1))
        for y in product([-1,0,1],repeat=k):
            data=[]
            for signs in product([-1,1],repeat=k):
                shift=sum(s*w for s,w in zip(signs,weights))
                p=exp(-sum((s*w/2-z)**2 for s,w,z in zip(signs,weights,y))/2)
                data.append((shift,p))
            for m in range(-14,15):
                val=fsum(p*counts[m-shift] for shift,p in data)/(32*2**k)
                assert val<=q*eta**k+1e-13
                cases+=1
    print("sign and reserve checks",cases)

def gradient(r):
    def w(x,y):return min(8*r,max(0,16*r-max(abs(x),abs(y))))
    s=0
    for x,y in product(range(-16*r-1,16*r+2),repeat=2):
        for i,j in [(x+1,y),(x,y+1)]:
            d=w(i,j)-w(x,y)
            assert abs(d)<=1
            s+=d*d
    assert s==sum(4*(2*t+1) for t in range(8*r,16*r))==768*r*r
    print("radius",r,"sum of squared adjacent weight differences",s/(8*r)**2)

def small():
    # Homogeneous eight-site ring, zero total. Only the reversible identities are tested.
    states=[tuple(1 if j in S else -1 for j in range(8)) for S in combinations(range(8),4)]
    prob={s:exp(0.4*sum(s[j]*s[j-1] for j in range(8))) for s in states}
    Z=fsum(prob.values())
    X={s:(s[0]+s[1]/2,s[4]+s[5]/2) for s in states}
    def sq(s,t):return sum((x-y)**2 for x,y in zip(X[s],X[t]))
    def kernel(s,t):return exp(-sq(s,t)/2)
    cap=max(fsum(prob[t]*kernel(s,t)/Z for t in states) for s in states)
    D=EB=0
    for s in states:
        for j in range(8):
            row=list(s)
            row[j],row[j-1]=row[j-1],row[j]
            t=tuple(row)
            mass=prob[s]*prob[t]/((prob[s]+prob[t])*Z)
            D+=mass*sq(s,t)/2
            EB+=mass*(1-kernel(s,t))
    assert 0<EB<=D
    # P projects onto constants. Check its trace contribution against the row cap.
    trPB=fsum(prob[s]*prob[t]*kernel(s,t)/Z**2 for s,t in product(states,repeat=2))
    assert 0<trPB<=cap<1
    var=fsum(prob[s]*sum(z*z for z in X[s])/Z for s in states)
    assert exp(-var/2)<=fsum(prob[s]*exp(-sum(z*z for z in X[s])/2)/Z for s in states)+1e-14
    print("states",len(states),"Tr B, Tr(P B), row cap, Tr(H B), D",1,*(round(x,8) for x in (trPB,cap,EB,D)))

if __name__=="__main__":
    reserve()
    for r in (1,2,5,11):gradient(r)
    small()
