"""Exact tests for the compressed deterministic dynamics. Standard Python."""
from fractions import Fraction as F
from itertools import product


def test_wall():
    from collections import Counter
    # Equal-volume input boxes (slot, first u digit, first y digit,
    # next u digit, first v digit). After wall the flux variable y is compressed.
    bins = Counter()
    for lane, digit, y, u1, v0 in product(range(3), range(6), range(5), range(4), range(2)):
        side, bit = divmod(digit,2)
        bins[side, u1, 2*lane+v0, 5*bit+y] += 1
    assert len(bins)==3*4*6*10 and max(bins.values())==1
    print("wall flux boxes checked:", len(bins))


def chain(n):
    # Expected signed hot minus cold energy in a flight immediately
    # following a wall, normalized here to 1 minus 0. Last wall labels
    # evolve independently of the future directions.
    pm = {(i,d):F(1,2*n) for i in range(n) for d in (-1,1)}
    u = {(i,d):1-F(i+(d==-1),n) for i,d in pm}
    from collections import defaultdict
    nxt = defaultdict(F)
    energy = defaultdict(F)
    for i,d in pm:
        v = i+(d==1)
        if v==0 or v==n:
            edge = (0,1) if v==0 else (n-1,-1)
            nxt[edge] += pm[i,d]
            energy[edge] += pm[i,d]*(v==0)
        else:
            for dest in ((v,1),(v-1,-1)):
                nxt[dest] += pm[i,d]/2
                energy[dest] += pm[i,d]*u[i,d]/2
    assert nxt==pm
    assert all(energy[z]==u[z]*pm[z] for z in pm)
    assert sum(energy.values())==F(1,2)
    assert all(energy[i,1]-energy[i,-1]==F(1,2*n*n) for i in range(n))
    return F(1,2*n*n)


if __name__=='__main__':
    test_wall()
    for n in range(1,201):
        flux=chain(n)
        if n in (1,2,10,50,200):
            print("length",n,"per-flight flux",flux)
    print("PASS for every directed edge at lengths 1 through 200.")
