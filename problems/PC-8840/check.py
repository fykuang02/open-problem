"""Checks of the frequency basis, momentum support and restart bound."""
from math import sin, pi
from itertools import combinations_with_replacement
import numpy as np

# b_j(x)=2*T_j(x/2), x=z+z^{-1}, z=e^{i pi/32}.
b=[[2],[0,1]]
for j in range(2,17):
    row=[0]+b[-1]
    for i,c in enumerate(b[-2]):
        row[i]-=c
    b.append(row)
assert np.prod([a[-1] for a in b[:-1]])==2
print("frequency basis triangular determinant 2")
print("b16 coefficients, low first",b[16])
# b16 also passes Eisenstein at 2
assert b[16][-1]==1 and all(x%2==0 for x in b[16][:-1]) and b[16][0]%4
w=lambda k:2*sin(pi*k/32)
support={k:[] for k in range(32)}
for t in combinations_with_replacement([-3,-2,-1,1,2,3],5):
    support[sum(t)%32].append(t)
assert support[15]==[(3,)*5] and support[16]==[]
print("five low factors producing 15,16",support[15],support[16])
freq=np.array([w(15),-w(15)]+[w(3)*h for h in (-5,-3,-1,1,3,5)])
# Normalized Gram matrix on a window of length 2*pi/w(3), centered at zero
G=np.sinc((freq[:,None]-freq[None,:])/w(3))
print("Gram minimum eigenvalue",format(np.linalg.eigvalsh(G)[0],".9f"))
assert np.linalg.eigvalsh(G)[0]>.1
# Test exact nonlinear forcing coefficient with all three low modes.
q=np.zeros(32,dtype=complex)
q[1:4]=[.27+.5j,.3-.4j,-.6-.9j]
q[-3:]=q[3:0:-1].conj()
pos=np.fft.ifft(q,norm="ortho").real
r=np.roll(pos,-1)-pos
force=np.fft.fft(r**5-np.roll(r**5,1),norm="ortho")
z=np.exp(2j*pi/32)
C=(1-z**(-15))*(z**3-1)**5/32**2
assert abs(force[15]-C*q[3]**5)<1e-15 and abs(force[16])<1e-15
print("forcing coefficient magnitude",format(abs(C),".10g"))
