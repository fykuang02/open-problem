"""Exact Fock-space test for verify_strip.py. Use Python 3.10+ and NumPy.
Place this file beside verify_strip.py or in the sibling directory 'other'.
No input tensors, external datasets or QR factorizations are used.
"""
from pathlib import Path
from contextlib import redirect_stdout
from itertools import combinations
import sys, random, io

base = Path(__file__).resolve().parent
sys.path.insert(0, str(base if (base/'verify_strip.py').exists() else base.parent/'upper'))
import verify_strip as st
import numpy as np


def check(pred, what):
    if not pred:
        raise ArithmeticError(what)


def fixture(active, seed):
    """Eight active sites, 120 frozen sites, 56 up and 56 down in total."""
    rng = random.Random(seed)
    up = set(rng.sample(sorted(set(range(128))-active), 53))
    down = set(rng.sample(sorted(set(range(128))-active), 54))
    mask = sum(1 << (2*i) for i in up)+sum(1 << (2*i+1) for i in down)
    ns = 0
    sites = []
    for i in range(128):
        site = [{} for _ in range(4)]
        p = ns
        ns += int(i in active)
        width = 2 if 0 < p < 8 else 1
        height = 2 if 0 < ns < 8 else 1
        fu = sum(x <= i for x in up)
        fd = sum(x <= i for x in down)
        for a in range(max(0,3-8+ns),min(3,ns)+1):
            for b in range(max(0,2-8+ns),min(2,ns)+1):
                key = (a+fu,b+fd)
                if i in active:
                    for s in range(4):
                        if not 0 <= a-(s&1) <= p or not 0 <= b-(s>>1) <= p:
                            continue
                        values = [rng.choice([-1,-1,0,1,1]) for _ in range(width*height)]
                        site[s][key] = np.array(values, dtype=np.int64).reshape(width,height)*(1<<18)
                else:
                    site[(mask>>(2*i))&3][key] = np.eye(width,dtype=np.int64)*(1<<20)
        sites.append(site)
    # Construct all amplitudes independently by ordinary matrix multiplication.
    # The denominator is 4**8 for every amplitude. Frozen tensors are identities.
    amps = {}
    for us in combinations(sorted(active),3):
        for ds in combinations(sorted(active),2):
            bits = mask+sum(1<<(2*j) for j in us)+sum(1<<(2*j+1) for j in ds)
            v = [1]
            for i in sorted(active):
                key = (sum(j <= i for j in us+tuple(up)),sum(j <= i for j in ds+tuple(down)))
                z = (sites[i][(bits>>(2*i))&3][key]//(1<<18)).tolist()
                v = [sum(x*y for x,y in zip(v,col)) for col in zip(*z)]
            amps[bits] = v[0]
    return sites,amps


def fock(amps,wrap=False):
    """All signs from removal then insertion on the 256-bit occupation string."""
    bonds = []
    for x in range(32):
        for y in range(4):
            for dx,dy,v in [(1,0,-5),(0,1,-5),(1,1,1),(1,-1,1)]:
                if x+dx >= 32 or (not wrap and not 0 <= y+dy < 4):
                    continue
                for s in (0,1):
                    bonds.append((8*x+2*y+s,8*(x+dx)+2*((y+dy)%4)+s,v))
    check(len(bonds)==(1000 if wrap else 812),'bonds')
    norm = energy = 0
    even = ((1<<256)-1)//3
    contributions = {(s,v):0 for s in (0,1) for v in (-5,1)}
    for bits,w in amps.items():
        if not w:continue
        norm += w*w
        energy += 40*w*w*(bits & (bits>>1) & even).bit_count()
        for i,j,v in bonds:
            if (bits>>i)&1 and not ((bits>>j)&1):
                cut = bits ^ (1<<i)
                other = cut | (1<<j)
                a = amps.get(other,0)
                if a:
                    sign = (-1)**((bits&((1<<i)-1)).bit_count()+(cut&((1<<j)-1)).bit_count())
                    contributions[i%2,v] += 2*v*w*a*sign
    energy += sum(contributions.values())
    check(norm>0 and all(contributions.values()),'nontrivial hopping')
    return norm*(1<<13),energy*2


def main():
    check((st.Q,st.D,st.C)==(1<<20,1<<45,1<<12),'units')
    for n,active in enumerate((set(range(8)),set(range(120,128)),
                  {3,4,5,6,7,9,10,11},{0,1,4,5,122,123,126,127})):
        sites,amps = fixture(active,17+n)
        for wrap in (False,True):
            expected = fock(amps,wrap)
            with redirect_stdout(io.StringIO()):
                got = st.contract(sites,wrap)
            check(expected==got,(expected,got))
            print("PASS",n+1,"wrapped" if wrap else "open",len(amps),"occupations, exact norm and energy",got)
    rng = random.Random(2091)
    x = np.array([rng.randint(-(1<<48),1<<48) for _ in range(192)],np.int64)
    y = np.array([rng.randint(-(1<<20),1<<20) for _ in range(192)],np.int64)
    for i in range(4):
        if i == 1:x.fill(-(1<<48));y.fill(1<<20)
        if i == 2:x.fill((1<<48)-1);y.fill(1<<20)
        if i == 3:x.fill(-1);y.fill(-1<<20)
        ref = (sum(map(lambda z:int(z[0])*int(z[1]),zip(x,y)))+(1<<19))//(1<<20)
        check(int(st.rounded(x,y))==ref==int(st.rounded(y,x,True)),'signed dot')
    print("PASS signed length-192 products in both directions")


if __name__=='__main__':
    main()
