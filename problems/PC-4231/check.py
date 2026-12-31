from fractions import Fraction as Q
p=Q(412,1000)
g=Q(1,100)
b=Q(49,10)
powers=[4+2*g-b,2+g-b*(1-p)+2*p,-b*(1-p)+4*p]
print('shell exponents',*[float(x) for x in powers])
assert all(x<0 for x in powers) and 5*p>2+g
pattern=[(-1)**bin(i).count('1') for i in range(16)]
m=[sum(x*i**k for i,x in enumerate(pattern)) for k in range(5)]
print('charge moments',m)
assert m[:4]==[0]*4 and m[4]!=0
# One straight-line Coulomb example, checked at increasing separations
for r in (100,1000,10000):
    odd=sum(Q(v,r+i) for i,v in enumerate(pattern))
    both=sum(Q(u*v,r+i-j) for i,u in enumerate(pattern) for j,v in enumerate(pattern))
    print('distance and rescaled fields', r,round(float(odd*r**5),6),round(float(both*r**9),6))
assert abs(float(odd*r**5)/m[4]-1)<.01
assert abs(float(both*r**9)/(70*m[4]**2)-1)<.01
