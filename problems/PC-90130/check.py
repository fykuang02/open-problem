from fractions import Fraction as Q
from math import sqrt

# Check floor choices in the box inclusion and two-step unshifting.
for m in range(8,100001):
    s,t,h = m//16,m//4,3*m//2
    assert m+t+2*s <= h
    assert 4*(t+1) >= m
    assert t+(h+1)//2 <= m
    assert 16*(2*s+1) >= m
print('integer inclusions and extension lengths passed m=8..100000')
# Diagnostic for the square-root telescoping step at constant K=1.
# pi(j)=1/(j+1), f(n)>=f(j)^2/H(j) for j<=n.
H,D = Q(1),1.0
for n in range(1,601):
    H+=Q(1,n+1)
    D+=1/n
    f=Q(n,n+1)
    assert f>=f*f/H
    assert sqrt(float(H))<=2*sqrt(float(f))*D
print('model sequence passed through n=600')
