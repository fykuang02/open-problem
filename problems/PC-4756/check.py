"""Compare the spin-pair sum with a finite Fock approximation in units omega=1."""
import numpy as np

beta = 3.
def pair_sum(e, a, t, s):
    # Subtract the O(1/nu^2) tail of the even combination.
    v = 2*np.pi*np.arange(1,10001)/beta
    u = np.tanh(beta*e/2)
    total = 0.
    for i,x in enumerate(e):
        for j,y in enumerate(e):
            if i == j:
                continue
            cc = x*y*np.cos(x*t)*np.cos(y*s)
            ss = np.sin(x*t)*np.sin(y*s)
            val = (v*v/(1+v*v))*(cc-v*v*ss)/((x*x+v*v)*(y*y+v*v))
            total += (a[i]*a[j])**2 * 4*u[i]*u[j] * (
                2*np.sum(val+ss/v**2)-ss*beta**2/12)/beta
    return total

def spin_photon(e, a, nb, g):
    d = 2**len(e)
    i = np.arange(d)
    M = sum(c*np.eye(d)[i ^ (1<<j)] for j,c in enumerate(a))
    H0 = np.diag(sum(c*((i>>j)&1) for j,c in enumerate(e)))
    q = np.diag(np.sqrt(np.arange(1,nb)/2),1)
    H = (np.kron(np.diag(np.arange(nb)+.5),np.eye(d))
         + np.kron(np.eye(nb),H0+(g*g/2)*M@M) + g*np.kron(q+q.T,M))
    E,U = np.linalg.eigh(H)
    p = np.exp(-beta*(E-E.min()))
    rho = (U*(p/p.sum()))@U.T
    parity = np.array([bin(k).count("1")%2 for k in range(d)])
    keep = (parity[:,None]==parity) & ~np.eye(d,dtype=bool)
    delta = -rho*np.tile(keep,(nb,nb))
    assert abs(np.trace(delta))<1e-13
    dep = U.T@delta@U / g**2
    X = U.T@np.kron(np.eye(nb),M)@U
    def evolve(t):
        return X*np.exp(1j*t*(E[:,None]-E))
    return lambda t,s: np.trace(dep@evolve(t)@evolve(s))

for gaps,weights in [([1.,1.],[1.,1.]),([.8,1.,1.3],[2.,1.,1.])]:
    e = np.array(gaps)
    a = np.array(weights)/np.linalg.norm(weights)
    points = [(s+r,s) for s in (0.,.45,np.pi/2) for r in (0.,.8)]
    target = np.array([pair_sum(e,a,t,s) for t,s in points])
    print("gaps",gaps,"predicted contrasts",np.round(target,7))
    assert target[0]>0 and target[-2]<0
    for nb in (10,14):
        prev = 1.
        for g in (.004,.002):
            exact = spin_photon(e,a,nb,g)
            obs = np.array([exact(t,s) for t,s in points])
            error = np.max(np.abs(obs-target))
            print("cutoff",nb,"g",g,"max scaled complex error %.4e"%error)
            assert error<1e-4 and error<.4*prev
            prev = error
