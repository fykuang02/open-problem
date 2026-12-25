"""Offline checks of endpoint blocks and an exact rational asymptotic coefficient bound."""
import math
from fractions import Fraction as F
import numpy as np

s, c = 8/17, 15/17
d = math.atan2(s, c)
E = np.diag([1., 0.])
X = np.kron(E, E)
T = np.kron(np.array([[s, c], [c, -s]]), np.eye(2))
worst = -10.
margin = 10.
count = 0


def rot(a):
    return np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])


for h2 in np.linspace(0, math.pi, 97):
    angles = [h2-d, h2, h2+d]
    delta = c*c*min(math.sin(a)**2 for a in angles)/13
    for a in angles:
        for sign in (-1, 1):
            D = np.kron(rot(d), rot(a*sign))
            H = (1+delta)*T - (X+D.T@X@D)/2
            largest = np.linalg.eigvalsh(H)[-1]
            worst = max(worst, largest)
            assert largest <= 1+1e-12
            for u in (1e-6, .01, .12, .25):
                Z = np.diag([1., 1., math.exp(u*(1+delta)), math.exp(u*(1+delta))])
                P = np.diag([math.exp(-s*u/2), 1., 1., 1.])
                A = P @ Z @ D @ np.linalg.inv(Z) @ P
                diff = s*u+20*u*u-math.log(np.linalg.norm(A, 2))
                assert diff > -1e-12
                margin = min(margin, diff)
                count += 1
print("Endpoint block checks:", count)
print("Generator maximum <= 1 + 1e-12 and all finite-tilt bounds passed.")

# Exact average bound using pi > 3.1415.
sr, cr = F(8, 17), F(15, 17)
lower = cr**2/13*(F(1, 2)-sr*(1+cr)/F(31415, 10000))
assert sr/(1+lower/2) < F(4676, 10000)
print("Improved width coefficient below 0.4676.")
print("Coefficient rounded to eight places:",
      format(s/(1+c*c/26*(.5-s*(1+c)/math.pi)), ".8f"))

# Independent state-vector comparison. Average over all computational inputs
# by propagating every column of the unitary at once.
def kicks(m, ring, h, t):
    bits = np.arange(2**m)[:, None] >> np.arange(m) & 1
    z = 1-2*bits
    e = z@h+d/2*np.sum(z[:, 1:]*z[:, :-1], axis=1)
    if ring:
        e += d/2*z[:, 0]*z[:, -1]
    local = np.array([[4, -1j], [-1j, 4]])/math.sqrt(17)
    U = np.ones((1, 1))
    for _ in range(m):
        U = np.kron(U, local)
    U *= np.exp(-1j*e)
    Z = z[:, m//2]
    V = np.eye(2**m)
    out = []
    for _ in range(t):
        V = U@V
        out.append((Z@(abs(V)**2)@Z)/len(Z))
    return np.array(out)


h = np.array([.91, .35, 1.81, 1.41, .38, 1.63, 1.09])
for n in (3, 5):
    r = (7-n)//2
    a = kicks(n, False, h[r:-r], n+1)
    b = kicks(7, True, h, n+1)
    assert np.max(abs(a[:n]-b[:n])) < 5e-13
    assert abs(a[-1]-b[-1]) > 1e-11
    print("Open width", n, "agrees through kick", n, "and differs on the next kick.")
