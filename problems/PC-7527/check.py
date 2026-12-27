"""Check the two transition phases and ordered cut counting."""
import numpy as np
from itertools import product

rng = np.random.default_rng(7527)
X, Z, I = np.array([[0.,1],[1,0]]), np.diag([1.,-1]), np.eye(2)
def op(*terms):
    a = np.array([[1.]])
    for v in terms:
        a = np.kron(a,v)
    return a

H = (op(Z,Z,I) + .5*op(I,Z,Z) - .4*op(X,I,I)
     - .3*op(I,X,I) -.7*op(I,I,X) + .15*op(I,I,Z))
K = H + .9*op(Z,I,I)
Y = op(I+.4j*X,I,I)/np.sqrt(1+.4**2)
B = op(I,I,Z)
e,U = np.linalg.eigh(H)
f,V = np.linalg.eigh(K)
u,v = U[:,0], V[:,0]
e -= e[0]
f -= f[0]
amp = v@Y@u
main = amp*(u@B@u-v@B@v)
for T in [1,5,15]:
    # Direct average of the matrix-valued evolution in the mixed basis.
    M = V@((V.T@Y@U)*np.exp(-.5*T**2*(e[None,:]-f[:,None])**2))@U.T
    val = v@(M@B-B@M)@u
    bound = np.exp(-.5*T**2*e[1]**2)+np.exp(-.5*T**2*f[1]**2)
    assert abs(val-main) <= bound+1e-12
    print(f"T={T} error={abs(val-main):.8g} bound={bound:.8g}")
grid = list(product(range(5),repeat=3))
d = lambda a,b: sum(abs(x-y) for x,y in zip(a,b))
for _ in range(12):
    A = {x for x in grid if rng.integers(2)}
    boundary = sum(d(x,y)==1 for x in A for y in grid if y not in A)
    for r in [1,2,4]:
        count = sum(d(x,y)<=r for x in grid for y in grid if (x in A)!=(y in A))
        assert count <= boundary*r*(2*r+1)**3
print("ordered cut pair bounds passed on 12 three-dimensional site sets")
