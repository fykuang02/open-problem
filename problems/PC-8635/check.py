"""Small CAR calculation of weighted current and resolvent inequalities."""
import numpy as np

# order dot up, dot down, left up, left down, right up, right down
n=6
D=2**n
i=np.arange(D)
a=[]
for j in range(n):
    b=np.zeros((D,D))
    q=i[((i>>j)&1)>0]
    b[q^(1<<j),q]=[(-1)**int(int(k)%(1<<j)).bit_count() for k in q]
    a.append(b)
N=[b.T@b for b in a]
g=[.24,.19]
eps=-.83
U=1.71
el=.17
f=[.76,.28]
H=eps*(N[0]+N[1])+U*N[0]@N[1]+el*sum(N[2:])
for l in range(2):
    for spin in (0,1):
        hop=a[spin].T@a[2+l*2+spin]
        H+=g[l]*(hop+hop.T)
E,V=np.linalg.eigh(H)
occ=[.44,.61,f[0],f[0],f[1],f[1]]
p=np.prod([x*np.diag(M)+(1-x)*(1-np.diag(M)) for x,M in zip(occ,N)],axis=0)
p0=V.T@np.diag(p)@V
d=V.T@a[0]@V
leads=[V.T@a[j]@V for j in (2,4)]
om=E[:,None]-E[None,:]
expect=lambda A: np.sum(A*p0.T)
evolve=lambda A,t: A*np.exp(1j*t*om)
s,w=np.polynomial.legendre.leggauss(22)
for t in [.28,1.35,3.9]:
    d1=evolve(d,t).conj().T
    I=[2*u*expect(d1@evolve(b,t)).imag for u,b in zip(g,leads)]
    lhs=I[0]/g[0]**2-I[1]/g[1]**2
    rhs=0j
    for u,weight in zip(.5*t*(s+1),.5*t*w):
        y=evolve(d,t-u)
        rhs+=2*(f[0]-f[1])*weight*np.exp(-1j*u*el)*expect(d1@y+y@d1)
    print("t %.2f weighted currents %.9f convolution %.9f"%(t,lhs,rhs.real))
    assert abs(lhs-rhs.real)<1e-10
for z in [.4+.2j,1.1+.36j,-.8+.04j]:
    G=np.sum(2/D*abs(d.T)**2/(z-om))
    rhs=abs(G)**2*sum(u*u for u in g)*(-(1/(z-el)).imag)
    assert -G.imag>=rhs-1e-12
print("Anticommutator resolvent inequalities verified.")
