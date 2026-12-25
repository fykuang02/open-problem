"""Direct Pauli calculation in the full and restricted operator spaces."""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key] = "1"
import itertools
import numpy as np
from scipy.sparse import coo_matrix
from scipy.linalg import eigh

g = 1.05
I,X,Y,Z = range(4)

def quad(n):
    words = []
    for j in range(n):
        words.append((I,)*j + (X,) + (I,)*(n-j-1))
        for k in range(j+1,n):
            for a,b in itertools.product((Y,Z),repeat=2):
                words.append((I,)*j + (a,) + (X,)*(k-j-1) + (b,) + (I,)*(n-k-1))
    assert len(words)==n*(2*n-1)
    return words

def generate(words,h):
    n = len(words[0])
    bonds = [(j,(Z,Z),-1) for j in range(n+1)]
    local = [(j,(a,),c) for j in range(1,n+1) for a,c in ((X,g),(Z,h)) if c]
    rows = {}
    x,y,data = [],[],[]
    for idx,w in enumerate(words):
        v = (0,)+w+(0,)
        for j,term,c in bonds+local:
            out = list(v)
            z = 1
            for k,a in enumerate(term,j):
                b = v[k]
                if b and a!=b:
                    z *= 1j if (b-a)%3==1 else -1j
                out[k] ^= a
            if z.imag:
                row = rows.setdefault(tuple(out),len(rows))
                x.append(row)
                y.append(idx)
                data.append(-2*c*z.imag)
    C = coo_matrix((data,(x,y)),shape=(len(rows),len(words))).tocsr()
    return rows,C

def first(M):
    w,v = eigh(M.toarray(),subset_by_index=(0,0))
    return w[0],v[:,0]

print('Full spaces, g=1.05. b is the right boundary contribution')
print('h   N   lambda      b/lambda    tested lower bound / actual gain')
for h in (0.,.1,.5):
    records = []
    for n in (2,3,4,5):
        words = list(itertools.product(range(4),repeat=n))[1:]
        rows,C = generate(words,h)
        gram = C.T@C
        lam,v = first(gram)
        b = sum(y*y for w,y in zip(rows,C@v) if w[-1]==Z)
        q = set(quad(n))
        assert lam <= first((lambda a:a.T@a)(C[:,[i for i,w in enumerate(words) if w in q]]))[0]+1e-10
        if records:
            n0,v0,l0,b0,w0 = records[-1]
            index = {w:i for i,w in enumerate(words)}
            x = np.zeros(len(words))
            p = np.zeros_like(x)
            for w,y in zip(w0,v0):
                x[index[w+(I,)]] = y
                if w[-1] in (X,Y):
                    word = w[:-1]+(w[-1]^Z,Y)
                    p[index[word]] = y*(-2 if w[-1]==X else 2)
            assert abs(p@p-b0)<1e-11
            assert abs(abs((C@p)@(C@x))-2*g*b0)<1e-10
            const = (1+2*(g+h+3))*(1+1/(2*g))+2
            lhs = b0*b0/(l0*const**4)
            assert l0-lam >= lhs-1e-10 and l0>lam
            print(f'{h:.1f} {n0:2} {l0:10.6f} {b0/l0:10.6f} {lhs/(l0-lam):12.7f}')
        records.append((n,v,lam,b,words))
print('Quadratic sector, g=1.05. columns give restricted minima')
print('N  N^4 lambda(0)   N^4 lambda(N^-2.5)   N^2 lambda(N^-1)')
for n in (4,8,12,16,20):
    words = quad(n)
    rows,C = generate(words,0.)
    rows2,C2 = generate(words,1.)
    J = C2[[i for w,i in rows2.items()
                                      if sum(a in (Y,Z) for a in w)%2]]
    # Parity separates the longitudinal commutator.
    assert not any(sum(a in (Y,Z) for a in w)%2 for w in rows)
    off = (J.T@J).toarray()
    assert np.max(abs(off-np.diag(np.diag(off))))<1e-12
    cost = []
    for w in words:
        pos = np.flatnonzero(w)
        cost.append(sum(w[i] in (X,Y) for i in pos)*4)
    assert np.allclose(np.diag(off),cost)
    M = C.T@C
    assert np.max(abs((C2.T@C2-M-J.T@J).toarray()))<1e-12
    vals=[n**p*first(M+h*h*(J.T@J))[0] for h,p in ((0.,4),(n**(-2.5),4),(1/n,2))]
    print(n,*(f'{x:.6f}' for x in vals))
print('Boundary mixing and longitudinal string costs checked.')
