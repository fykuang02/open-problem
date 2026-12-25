"""Check both step conventions, coherent defects and the projected periodic orbit."""
import numpy as np
from scipy.optimize import root
from scipy.integrate import solve_ivp
from scipy.linalg import eigh

def quantum(N,lam,Delta,V,eps,m):
    words = [j for j in range(1<<N) if j.bit_count()==N//2]
    idx = {v:i for i,v in enumerate(words)}
    Z = np.array([sum((-1)**(j+1)*((v>>j)&1) for j in range(N)) for v in words])
    diag = np.array([sum(((w>>j)&1)*((w>>((j+1)%N))&1)
                             for j in range(N)) for w in words])
    K = np.zeros((len(words),len(words)))
    B = np.zeros_like(K)
    for a,v in enumerate(words):
        for j in range(N):
            i = (j+1)%N
            if (v>>i^v>>j)&1:
                b = idx[v^(1<<i)^(1<<j)]
                K[b,a] = 1 if i or (N//2)%2 else -1
                if j%2==0:
                    B[b,a] = 1
    def step(H):
        e,U = eigh(H)
        return (U*np.exp(-1j*e))@U.T
    P = step((np.pi/2-eps)*B)
    D = step(V*K+np.diag(lam*diag+Delta*Z))
    e0 = np.eye(len(words))[np.argmax(Z)]
    def phase_sum(x):
        return sum(np.exp(-1j*x*i) for i in range(m))
    f = lambda x: np.exp(-.5j*x)*np.sinc(x/(2*np.pi))
    ans = []
    for first,F,sgn in [('D',P@D,1),('P',D@P,-1)]:
        a,b = lam-2*sgn*Delta,lam+2*sgn*Delta
        h = lambda d: 1j*(eps*(1 if first=='D' else np.exp(-1j*d))-V*f(d))
        intra = (h(b)+np.exp(-1j*b)*h(a))*phase_sum(2*lam)
        leak = V**2*(abs(f(a))**2+abs(f(b))**2)*abs(phase_sum(3*lam))**2
        predicted = 2*(abs(intra)**2+leak)
        wave = np.linalg.matrix_power(F,2*m)@e0
        loss = 1-np.dot(abs(wave)**2,Z)/(N//2)
        ans.append(loss-predicted)
    return np.array(ans)

for lam in (.7,2*np.pi/3):
    for m in (1,4):
        def error(t):
            return quantum(8,lam,.7,t,.3*t,m)
        e1,e2 = abs(error(.002)),abs(error(.001))
        assert max(e2)<2.e-7
        assert max(e2)<=max(e1)*.25+1.e-11
        print("lambda %.6f m %d max residual x 1e9 %.5f" %
              (lam,m,max(e2)*1.e9))

def classical(V,lam,Delta):
    def two(xy):
        x,y = xy
        z = np.sqrt(1-x*x-y*y)
        n = np.array([x,y,z])
        U = np.array([[1,0],[0,1],[-x/z,-y/z]])
        for _ in range(2):
            def rhs(t,s):
                x,y,z = s[:3]
                a = 2*Delta-lam*z
                M = np.array([[0,-a,lam*y],[a,0,-lam*x-2*V],[0,2*V,0]])
                return np.r_[[-a*y,a*x-2*V*z,2*V*y],
                             (M@s[3:].reshape(3,2)).ravel()]
            u = solve_ivp(rhs,[0,1],np.r_[n,U.ravel()],method='DOP853',
                          rtol=2.e-12,atol=2.e-14)
            assert u.success
            F = np.diag([1,-1,-1])
            n = F@u.y[:3,-1]
            U = F@u.y[3:,-1].reshape(3,2)
        return n,U[:2]
    sol = root(lambda w: two(w)[0][:2]-w,[0,0],tol=1.e-11)
    n,A = two(sol.x)
    assert np.linalg.norm(n[:2]-sol.x)<1.e-10 and n[2]>0
    assert abs(np.linalg.det(A)-1)<1.e-9
    print("V %.2f near-pole return" % V,*["%.7f"%v for v in n],
          "trace %.7f"%np.trace(A))
classical(.0,.7,.7)
classical(.1,.7,.7)
