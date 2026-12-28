"""Exact upper bounds for the spin-half infrared integral."""
from fractions import Fraction as Q

A = Q(51, 400)
u = Q(1, 12)
trial = Q(1, 8) + u/(16*(1+u*u)) - 3*u*u/(8*(1+u*u)**2)
assert trial > A
print("Dimer trial", trial, float(trial))

def poly_mul(f,g):
    h = [0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            h[i+j] += x*y
    return h

# After dividing the squared-majorant gap by g, use its decreasing
# derivative and positive value at 1.
r = Q(13,100)
q = poly_mul(poly_mul([1,-r],[1,-r]),[1,1])
q[0] -= 1
q[1] -= 4*A
assert q[0] == 0 and q[-1]>0 and q[2]+2*q[3]<0 and sum(q)>0
f = poly_mul([Q(1,4),Q(3,4)],poly_mul([1,-r],[1,1]))
h = [Q(1,4),Q(-3,4),Q(3,4),Q(-1,4)]
M = 600
pi_lo,pi_hi = Q(314159,100000),Q(314160,100000)
def moments(pi):
    v = [Q(1),2/pi]
    for j in range(2*M+2):
        v.append(v[j]*(j+1)/(j+2))
    return v
lo,hi = moments(pi_hi),moments(pi_lo)
def bound(p,start):
    return sum(x*(hi if x>0 else lo)[start+j]**2 for j,x in enumerate(p))
part = (bound(h,0)+sum(hi[2*j]*bound(f,2*j) for j in range(M)))/2
tail = Q(2,3*42)
assert 42**2 < 3*M-2
H = Q(735,1000)
print("Integral, partial upper and tail upper", float(part), float(tail))
assert part+tail < H
a_lo,a_hi = Q(357,1000),Q(358,1000)
assert a_lo*a_lo<A<a_hi*a_hi
deriv = H/(4*a_lo)*(1+4*A/(1+4*A))
gap = Q(1,16)+3*A/4-a_hi*H/2-Q(16,100)/(2*pi_lo)
print("Loss derivative upper", float(deriv))
print("Large-distance margin lower", gap, float(gap))
assert deriv < Q(3,4) and gap > Q(1,1000)
