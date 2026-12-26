"""Enumerate conditional entropies on a periodic strip and invert a path."""
from itertools import product
from math import log
import numpy as np

beta = .66
N = 12
sites = [(x, y) for x in range(6) for y in range(2)]
edges = [(k, sites.index(((x+1) % 6, y))) for k, (x, y) in enumerate(sites)]
edges += [(x, x+1) for x in range(0,N,2)]
i, j = np.array(edges).T
rng = np.random.default_rng(1547)
blocks = [np.arange(4), np.arange(6,10)]
shell = np.array([4,5,10,11])
states = np.array(list(product([1,-1],repeat=4)))
p, q = np.indices((16,16)).reshape(2,-1)
overlap = (states[p]*states[q]).sum(axis=1)
x = (overlap/4)**2
H = np.array(list(product([1,-1],repeat=N)))
bond = H[:,i]*H[:,j]


def energies(J, block, outer):
    s = np.zeros((16,N))
    s[:,block] = states
    s[:,shell] = outer
    return beta*(s[:,i]*s[:,j])@J


def KL(a, b):
    nz = a > 0
    return a[nz]@np.log(a[nz]/b[nz])


def packed(J):
    # Each row in 'weights' is the single-replica partition vector for a block.
    rows = []
    weights = [[np.exp(energies(J,k,b)) for k in blocks] for b in states]
    zext = np.array([np.exp(beta*J[-4]*b[0]*b[1]+beta*J[-1]*b[2]*b[3]) for b in states])
    for a, b, ext in zip(p, q, overlap):
        l, r = (u[p]*v[q] for u,v in zip(weights[a],weights[b]))
        lw = np.bincount(4+overlap, weights=l, minlength=9)
        rw = np.bincount(4+overlap, weights=r, minlength=9)
        need = 4-ext-overlap
        rx = np.where((need>=0) & (need<=8), rw[need.clip(0,8)], 0)
        lx = np.where((need>=0) & (need<=8), lw[need.clip(0,8)], 0)
        u = l*rx
        v = r*lx
        t = u.sum()
        assert abs(v.sum()/t - 1) < 1.e-11
        # Both block energies include shell-only bonds, so remove one copy.
        fac = 1/(zext[a]*zext[b])
        rows.append([fac*l.sum()*r.sum(), fac*t, KL(u/t,l/l.sum()),
                     KL(v/t,r/r.sum()), x@u/t, x@l/l.sum(), x@v/t, x@r/r.sum()])
    data = np.array(rows)
    den, num = data[:,:2].sum(axis=0)
    direct = np.exp(beta*bond@J)
    assert abs(den/direct.sum()**2-1)<1.e-11
    # Independent check of exact q=0 weight by summing over overlap masks.
    ix = np.arange(1 << N)
    zero = ix[H.sum(axis=1) == 0]
    numerator = sum(direct@direct[ix ^ a] for a in zero)
    assert abs(num/numerator-1)<1.e-11
    means = (data[:,1]@data[:,2:])/num
    cost = -log(num/den)
    assert means[0]+means[1] <= cost+1.e-10
    for k in (0,1):
        e = means[2+2*k:4+2*k]
        assert np.diff(np.sqrt(e))[0]**2 <= means[k]+1.e-10
    print('cost and two kernel entropies', *(round(v,7) for v in [cost,*means[:2]]))
    print('raw and refill means by block', *(round(v,7) for v in means[2:]))


def path(J):
    w = np.exp(beta*bond@J)
    w /= w.sum()
    ids = np.array([0,2,4,6])
    val = 0.
    for take in product([0,1], repeat=len(ids)):
        v = w.copy()
        cn = 1.
        fac = 1.
        g = np.ones(len(w))
        for e, hit in zip(ids,take):
            c, s = np.cosh(2*beta*J[e]), np.sinh(2*beta*J[e])
            fac *= (-1 if hit else c)/s
            if hit:
                ratio = c-s*(bond[:,e]@v)
                cn *= ratio
                tilt = np.exp(-2*beta*J[e]*bond[:,e])
                v *= tilt/ratio
                g *= tilt
        assert abs(cn - w@g)<1.e-10
        val += fac*cn
    target = (H[:,0]*H[:,8])@w
    assert abs(val-target)<1.e-10
    print('inverted and direct correlation', round(val,7), round(target,7))


for J in (rng.choice([-1.,1.],len(edges)), rng.normal(size=len(edges))):
    packed(J)
    path(J)
