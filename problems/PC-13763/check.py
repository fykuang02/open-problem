"""Small PXP ring, verify normalized packet identities independently."""
import itertools
import numpy as np

L = 10
words = [s for s in itertools.product(range(2),repeat=L)
         if not any(s[j-1]*s[j] for j in range(L))]
idx = {s:i for i,s in enumerate(words)}
B = {(0,0):np.array([[0.,-1],[1,0]]),
     (1,0):np.diag([0.,-np.sqrt(2)]),
     (0,1):np.diag([np.sqrt(2),0.])}
n = len(words)
phi = np.zeros(n)
H = np.zeros((n,n))
odd = H.copy()
for i,s in enumerate(words):
    v = np.eye(2)
    for j in range(0,L,2):
        v = v @ B[s[j:j+2]]
    phi[i] = np.trace(v)
    for j in range(L):
        w = s[:j]+(1-s[j],)+s[j+1:]
        if w in idx:
            H[i,idx[w]] = 1
            odd[i,idx[w]] = int(j%2==0)
assert np.linalg.norm(H@phi)<1.e-9
X = odd@phi
X /= np.linalg.norm(X)
E,Q = np.linalg.eigh(H)
a = Q.T@X
eps = 1.e-8
z = abs(E)<eps
print("L, dim, weight at zero:",L,n,round(np.linalg.norm(a[z])**2,9))
# Open two-cell test at every position, compressed to the constrained basis.
rows = []
for s in itertools.product(range(2),repeat=4):
    rows.append((B.get(s[:2],np.zeros((2,2))) @
                 B.get(s[2:],np.zeros((2,2)))).ravel())
A = np.array(rows)
P = A @ np.linalg.pinv(A)
def mat(s):
    return sum(2**(3-j)*s[j] for j in range(4))
def get_test(j):
    w = [s[j:]+s[:j] for s in words]
    return np.array([[P[mat(s),mat(t)] if s[4:]==t[4:] else 0.
                      for s in w] for t in w])
Ps = [get_test(j) for j in range(0,L,2)]
G = Q.T @ (np.eye(n)-Ps[0]) @ Q
Delta = 0.9
K = np.maximum(0.,1-abs(E[:,None]-E[None,:])/Delta)
exact = a @ (K*G) @ a
edges = np.unique(np.r_[0.,E % Delta,Delta])
mean = 0.
count = 0
for l,r in zip(edges[:-1],edges[1:]):
    if r-l<1.e-11:
        continue
    labels = np.floor((E-(l+r)/2)/Delta)
    for i in set(labels):
        b = a*(labels==i)
        norm = np.linalg.norm(b)
        mean += (r-l)/Delta * b@G@b
        if norm<eps:
            continue
        v = Q@b / norm
        eta = np.sqrt(max(0.,1-v@Ps[0]@v))
        d = a*(labels==i)*(~z)
        if np.linalg.norm(d)<eps:
            continue
        proj = Q@d / np.linalg.norm(d)
        for P0 in Ps:
            assert abs(v@P0@v-v@Ps[0]@v)<1.e-8
            assert proj@P0@proj >= max(0.,np.linalg.norm(d)/norm-eta)**2-1.e-8
        count += 1
assert abs(exact-mean)<1.e-9
print("shift average and triangle kernel: %.9f %.9f"%(mean,exact))
print("nonempty projected packet tests:",count)

# Exact rational certificate at L=10 in the full constrained basis.
import sympy as sp
Bs = {(0,0):sp.Matrix([[0,-1],[1,0]]),
      (1,0):sp.diag(0,-sp.sqrt(2)),
      (0,1):sp.diag(sp.sqrt(2),0)}
phiQ = []
for s in words:
    F = sp.eye(2)
    for j in range(0,L,2):
        F *= Bs[s[j:j+2]]
    phiQ.append(sp.simplify(F.trace()/sp.sqrt(2)))
assert all(a.is_integer for a in phiQ)
f = sp.Matrix(odd.astype(int)) @ sp.Matrix(phiQ)
K = sp.Matrix(H.astype(int))
R = sp.Matrix.hstack(*K.nullspace())
proj = R @ (R.T@R).inv() @ (R.T @ f)
assert K @ proj==sp.zeros(n,1)
assert R.T @ (f-proj)==sp.zeros(R.cols,1)
print("L=10: exact rank, defect norm squared, zero mass:",
      n-R.cols, f.dot(f),proj.dot(proj)/f.dot(f))
