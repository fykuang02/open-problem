"""Exact scalar checks for HARMONICS.md, using the packet inequality as input."""
from fractions import Fraction as Q


def check(flag):
    if not flag:
        raise ArithmeticError("harmonic comparison failed")


T = [Q((19-j)*(20-j), 400) for j in range(19)]
check(T[0] == 1-Q(1,20))
for j in range(1,20):
    check(T[j-1]-(T+[0])[j] == Q(2*(20-j),400))
c = Q(1,60)
R = (1-2*c)/8 + 2*c/20 + c*c*sum(t*t for t in T)
K = sum((j+Q(1,2))**2*((j==0)-c*t)**2 for j,t in enumerate(T))
bound = 2*(R+Q(5,12)*K/81)
check(bound == Q(34980849151,139968000000) < Q(249921,10**6))
print("PASS disk bound", bound)
u = [2,4,7,9,10,9,7,4,2]
v = [sum(u[i]*u[i+j] for i in range(9-j)) for j in range(9)]
check(v == [400,378,321,242,161,92,44,16,4])
K2 = sum(j*j*z*z for j,z in enumerate(u,-4))
C = sum(z*z for z in v[2:])
check(K2==970 and C==198198)
margin = v[1]*Q(14,100)-Q(v[0],8)-Q(5,12)*K2/256
check(margin>0 and margin**2>4*C*Q(2,10**6))
print("PASS harmonic implication, squared slack",margin**2-4*C*Q(2,10**6))
