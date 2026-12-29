from cmath import exp,pi
energies=(-2,0,1,3)
vectors=[(1,1j,0,1), (1j,0,1,1), (0,1,1,-1j)]
def quadratic(u):
    return sum(abs(sum(z.conjugate()*x for x,z in zip(u,w)))**2 for w in vectors)/9
times=[2*pi*j/13 for j in range(13)]
f=[(1+exp(1j*t))/13 for t in times]
K=sum(map(abs,f))
for E in energies:
    assert abs(sum(w*exp(-1j*t*E) for t,w in zip(times,f))-int(E in (0,1)))<1e-12
from itertools import product
for u in product((0,1,-1,1j),repeat=4):
    a=quadratic((0,u[1],u[2],0))
    b=K*sum(abs(w)*quadratic([x*exp(1j*E*t) for x,E in zip(u,energies)]) for t,w in zip(times,f))
    assert a<=b+1e-12
    assert a+1e-12 >= (abs(u[1])**2+abs(u[2])**2)/9
print('projector frequencies checked',len(energies))
print('quadratic comparisons',4**4)
