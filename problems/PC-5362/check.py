"""Finite checks of the twist cost and the grouping identity, standard library."""
import math, cmath, itertools, collections
for R in (8,32,128,512):
    groups=collections.defaultdict(list)
    for r in range(3,3*R+1):
        if R <= r-r//3 < 2*R:
            groups[r//3].append(r)
    cost=math.fsum(math.sqrt(math.fsum(r**-3 for r in g)) for g in groups.values())
    assert R//2<=len(groups)<=R and max(map(len,groups.values()))<=3
    assert .05 < math.sqrt(R)*cost < 1
    print("R, shapes, normalized cost",R,len(groups),round(math.sqrt(R)*cost,8))
for L in (5,9,17):
    for r in range(3,6*L):
        for charges in [(1,0,-1),(-2,1,1)]:
            xs=(0,r//3,r)
            count=0
            for j in range(-r,L+2):
                phase=sum(q*((j+x) if 0<j+x<=L else 0) for q,x in zip(charges,xs))
                angle=2*math.pi*phase/L
                change=cmath.exp(1j*angle)+cmath.exp(-1j*angle)-2
                assert abs(change+4*math.sin(angle/2)**2)<2e-14
                count+=bool(phase%L)
                assert abs(change)<=min(4,(2*math.pi*sum(map(abs,charges))*r/L)**2)+1e-13
            assert count<=3*L
words={t:{1,2+(t%3),t} for t in range(6,29)}
for X in itertools.combinations(range(1,29),3):
    groups=collections.defaultdict(list)
    for t,w in words.items():
        s=w.intersection(X)
        if s: groups[tuple(sorted(s)),t in s].append(t)
    for (s,inside),tips in groups.items():
        if inside: assert len(tips)<=len(X)
        else:
            residual=[words[t].difference(X) for t in tips]
            assert all(t in a and len(a)<3 for t,a in zip(tips,residual))
            assert len(set(tips))==len(tips)
print("Passed all wrap, cost and repeated-spectator partitions.")
for W in words.values():
    for U in list(words.values())+[{31,32}]:
        common=W&U
        nonempty=sum((-1)**(n+1) for n in range(1,4)
                     for T in itertools.combinations(common,n))
        assert nonempty==int(bool(common))
        assert 1-nonempty==int(W.isdisjoint(U))
print("Overlapping and disjoint pair inclusion-exclusion passed.")
