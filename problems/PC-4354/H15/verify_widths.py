"""Four-field dual certificates with discrete transverse momenta."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_nambu import ROWS, G, Q, check, certificate
from math import isqrt

# W, energy cap in 1e-6, amplitude caps in 1e-5 for 00, 0pi, pi0.
cases = [
    (4, -667610, 39135,24070,23352),
    (8, -662600, 39459,23978,23988),
    (16,-662600, 39436,23973,23974),
    (32,-662600, 39436,23972,23972),
    (64,-662600, 39436,23972,23972),
]
for width, energy, *targets in cases:
    out=[]
    for (line,swap),target in zip(((2,False),(5,False),(5,True)),targets):
        row=ROWS[line]
        c=certificate(row,width,swap)
        x=(Q(energy,G)+c)/Q(row[1],G)
        upper=x*x/2
        check(x>0,"ratio")
        rounded=isqrt(upper.numerator*10**10//upper.denominator)+1
        check(upper<Q(rounded,10**5)**2,"outward rounding")
        check(rounded<=target,"width threshold")
        out.append(target)
    check(len(out)==3,"three mode caps")
    print("PASS circumference",width,"energy in 1e-6",energy,"00, 0pi, pi0 in 1e-5",*out)
