"""Worst-case tube geometry and exact expected rewards for fair signs."""
from fractions import Fraction
from math import comb,sqrt
cases=0
for B in (512,1024,2048):
    for r in (8,16):
        D=B*r
        for q in (3,4,5):
            for delta in (0,1,3):
                # slope q/4, vertical offset delta/4
                picked=set()
                for x in range(D//4,3*D//4):
                    base=Fraction(q*x+delta,4)
                    jump=Fraction(32*min(x,D-x),B)
                    plus=base+jump
                    minus=base-jump
                    eps=Fraction(16*r,63)+2
                    lo=(plus-2*r).__ceil__()
                    hi=(plus+2*r).__floor__()
                    assert lo<=plus-eps<=plus+eps<=hi
                    for y in range(lo//r,hi//r+1):picked.add((x//r,y))
                    assert (minus+eps)//r+2<lo//r
                    cases+=1
                assert 1<=len(picked)<=8*B
print("central columns checked",cases)
for M in (1,2,15,64,255,1024):
    gain=Fraction(sum(max(0,2*k-M)*comb(M,k) for k in range(M+1)),2**M)
    assert gain**2>=Fraction(M,12)
    print(M,"normalized sign reward",round(float(gain)/sqrt(M),7))
