from fractions import Fraction as F
from itertools import product

# Stop a planar four-edge square exploration once three sites are seen.
# Bit order is adaptive. Unused suffix bits are still counted.
edges = [(0,1),(0,2),(1,3),(2,3)]
def reaches_three(bits):
    seen = {0}
    remaining = list(edges)
    for bit in bits:
        crossing = next((e for e in remaining if (e[0] in seen) != (e[1] in seen)), None)
        if crossing is None:
            break
        remaining.remove(crossing)
        if bit:
            seen.update(crossing)
        if len(seen) >= 3:
            return True
    return False

events = [sum(bits) for bits in product([0,1], repeat=8) if reaches_three(bits)]
def T(p, tilt=1):
    return sum((tilt*p)**k*(1-p)**(8-k) for k in events)
assert T(F(1,2)) == F(1,2)
rates = [F(j,9) for j in range(1,9)]
for r,s in product(rates, repeat=2):
    B = 1+(r-s)**2/(s*(1-s))
    v = r*r/(s*B)
    assert T(r)**2 <= T(s)*B**8*T(v)
    assert T(r,s) == (1-r+r*s)**8*T(r*s/(1-r+r*s))
print("Successful padded strings",len(events),"of",2**8)
print("Exact likelihood comparisons and exponential tilts",len(rates)**2,"each")
