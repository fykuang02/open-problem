"""Independent small-ring checks. The Euler limit is proved in the text."""
import numpy as np

def check(l):
    d = 2**l
    theta = np.pi/l
    z = np.exp(2j*theta*np.arange(l))
    states = np.arange(d)
    id_ = np.eye(d)
    H = np.zeros((d,d))
    K = np.zeros((l*d,l*d),complex)
    M = np.zeros_like(K)
    R = np.hstack([np.diag(1-2*((states >> i)&1)) for i in range(l)])
    one = np.vstack([id_]*l)
    for i in range(l):
        for j in range(l):
            if i == j:
                continue
            a,b = [slice(h*d,h*d+d) for h in [i,j]]
            u = ((states >> i)^(states >> j)) & 1
            P = id_[states^(u<<i)^(u<<j)]
            D = (theta**2/2)/np.sin(theta*(i-j))**2 * P
            H += D/2
            K[a,b] = 2*theta*z[j]/(z[i]-z[j])*P
            M[a,b] = -1j*D
            M[a,a] += 1j*D
    HH = np.kron(np.eye(l),H)
    F = np.diag(np.repeat(z,d))
    def comm(a,b):
        return a@b-b@a
    def ok(x):
        assert np.max(np.abs(x)) < 1.e-10
    ok(K-K.conj().T)
    ok(1j*comm(HH,K)-comm(M,K))
    ok(1j*(H@R-R@HH)+R@M)
    ok(M@one)
    ok(comm(F,M)-1j*theta*F@K)
    grid = theta*(1-l+2*np.arange(l))
    e,V = np.linalg.eigh(K)
    distance = abs(e[:,None]-grid)
    ok(distance.min(axis=1))
    ok(distance.min(axis=0))
    total = np.zeros_like(H,dtype=complex)
    weights = []
    # Polarized stationary product state with up-spin probability 0.73.
    mass=np.array([.73**(l-int(b).bit_count())*.27**int(b).bit_count() for b in states])
    row=R-.46*one.T
    for j,k in enumerate(grid):
        U = V[:,distance[:,j]<1.e-8]
        q = R@F@U@(U.conj().T@one)/np.sqrt(l)
        ok(comm(H,q)-theta*k*q)
        weights.append(np.vdot(q,q).real/d)
        qp=row@F@U@(U.conj().T@one)/np.sqrt(l)
        ok(np.array(np.vdot(qp,qp*mass)-(1-.46**2)/l))
        total += q
    ok(total-R@F@one/np.sqrt(l))
    ok(np.array(sum(weights)-1))
    ok(np.asarray(weights)-1/l)
    # At the second harmonic (D) has exactly the singletons and pairs.
    w = 4j
    A = K[::d, ::d]
    G = np.linalg.inv(w*np.eye(l)-A)
    expected = np.trace(G)/l
    for i in range(l):
        for j in range(i):
            idx = [i,j]
            expected += theta/l*np.linalg.det(G[np.ix_(idx,idx)])*(z[i]/z[j]+z[j]/z[i])
    q2 = R@F@F@np.linalg.solve(w*np.eye(l*d)-K,one)
    ok(np.array(np.vdot(R@F@F@one,q2)/(l*d)-expected))
    # A naive exact closure for m=2 fails.
    bare = R@F@F@one
    err = comm(H,bare)/(2*theta)-R@F@F@K@one
    error = np.linalg.norm(err)/np.sqrt(d*l)
    assert error>1.e-4
    print("L",l,"grid and m=1 passed, weights",
          " ".join("%.5f" % w for w in weights),"m=2 error %.5f" % error)

for l in range(3,7):
    check(l)
