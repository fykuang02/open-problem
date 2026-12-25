"""Verify the ordered expansion, exact phase moments and a second-level bound."""
import numpy as np
from itertools import product

a = (np.sqrt(5) - 1) / 2
k = 0.83
g = 0.014
lam = g * np.sin(k)
d = np.diag([np.exp(1j*k), np.exp(-1j*k)])
p = np.vstack([np.diag(d), np.ones(2)])
mp = np.linalg.matrix_power
e = lambda t: np.exp(2j * np.pi * t)

def transfer(n, x, y):
    s = np.zeros((2, 2), complex)
    t = s.copy()
    b = np.eye(2)
    free = np.eye(2)
    for j in range(n):
        c = np.cos(2*np.pi*(y+j*x+j*(j-1)*a/2))
        z = np.exp(-2j*(j+1)*k)
        h = 1j*g*c*np.array([[1,z],[-z.conjugate(),-1]])
        t += h @ s
        s += h
        b = (np.eye(2) + h) @ b
        free = np.array([[2*np.cos(k)-2*lam*c,-1],[1,0]]) @ free
    assert np.allclose(b, mp(d,-n) @ np.linalg.inv(p) @ free @ p, atol=2.e-11,rtol=0)
    return b,s,t

for n in (4,8,16,32):
    b,s,t = transfer(n,0.137,0.811)
    # This independent expansion uses polynomial coefficients in the unscaled product.
    u = np.eye(2)
    v = np.zeros((2,2))
    w = v.copy()
    for j in range(n):
        c = np.cos(2*np.pi*(0.811+j*0.137+j*(j-1)*a/2))
        f = np.array([[2*np.cos(k),-1],[1,0]])
        h = np.diag([-2*lam*c,0])
        u,v,w = f@u,f@v+h@u,f@w+h@v
    for h,coef in [(v,s),(w,t)]:
        assert np.max(abs(mp(d,-n) @ np.linalg.inv(p) @ h @ p - coef))<1.e-11

print(" n   <|S|^2>/n  <|S|^4>/n^2  max <|B2|^2>/n^2")
for n in (8,16,32,64,128):
    j = np.arange(n)
    # Exact torus quadrature in exact arithmetic by Fourier support.
    x = np.arange(4*n+1)[:,None] / (4*n+1)
    z = e(x*j+j*(j-1)*a/2)
    t = np.exp(-2j*k*(1+j))
    S = np.array([(z*e(y/5)).real @ t for y in range(5)])
    second = np.mean(abs(S)**2)/n
    assert abs(second-0.5)<2.e-12
    areas = []
    for r,s in product([1,-1],repeat=2):
        f = z**r * t
        h = z**s * np.exp(0.37j*j)
        val = (f * (np.cumsum(h,axis=1) - h)).sum(axis=1)
        # Re-evaluate by grouping the (x-) Fourier coefficients exactly.
        u,v = np.tril_indices(n,-1)
        poly = np.zeros(4*n+1,complex)
        np.add.at(poly,r*u+s*v,f[0,u]*h[0,v])
        m2 = np.mean(abs(val)**2)
        assert np.allclose(m2,np.vdot(poly,poly).real)
        areas.append(m2/n**2)
    print("%3d    %.6f    %.6f      %.6f" %
          (n,second,np.mean(abs(S)**4)/n**2,max(areas)))

# Independent Dirichlet count from a continuously lifted endpoint angle.
n = 24
j = np.arange(n)
pot = 2*np.cos(2*np.pi*(.21+.35*j+a*j*(j-1)/2))
free = np.diag(np.ones(n-1),1)+np.diag(np.ones(n-1),-1)
def count(s,E):
    return np.sum(np.linalg.eigvalsh(free+s*np.diag(pot))<=E)
for E in (-.37,.22,1.35):
    ts = np.linspace(0.,.41,2501)
    u,v = np.ones(len(ts)),np.zeros(len(ts))
    for b in pot:
        u,v = (E-ts*b)*u-v,u
    angles = np.unwrap(np.angle(u+1j*v))
    assert np.max(abs(np.diff(angles)))<.2
    level = np.floor((angles-np.pi/2)/np.pi)
    change = count(ts[-1],E)-count(0,E)
    assert change==level[0]-level[-1]
    # Variation of constants at imaginary part 1/n.
    B,C,R = np.eye(2),np.eye(2),np.eye(2)
    for b in pot:
        h = np.array([[E-.04*b,-1.],[1.,0.]])
        e11 = np.diag([1.,0.])
        new = h@B
        R = (np.eye(2)+1j/n*np.linalg.solve(new,e11@B))@R
        B,C = new,(h+1j/n*e11)@C
        assert np.allclose(B@R,C)
    print("energy %.2f count change %d, complex product matched"%(E,change))
