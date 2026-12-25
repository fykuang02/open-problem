"""Leading optical coefficients of an A-B-A extended Hubbard emitter."""
import numpy as np
from scipy.integrate import solve_ivp
from threadpoolctl import threadpool_limits

powers = [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
adds = [(k,i,j) for k,c in enumerate(powers) for i,a in enumerate(powers)
        for j,b in enumerate(powers) if tuple(np.add(a,b))==c]
U,V = 12.,4.
omega = 1.
harmonics = (3,5)
T = 2*np.pi/omega
Id = np.eye(4)
N = np.diag([0,1,1,2])
D = np.diag([0,0,0,1])
# Site order: empty, up, down, up-down.
def operators(L,active):
    size = 4**L
    w = np.arange(size)
    H = np.zeros(size)
    hop = np.zeros((size,size),complex)
    n = []
    for j in range(L):
        k = 2*(L-j-1)
        u,d = (w>>k)&1,(w>>(k+1))&1
        H += U*(u*d)
        n.append(u+d)
    for j in active:
        H += V*n[j]*n[j+1]
        for spin in range(2):
            k = 2*(L-j-2)+spin
            cols = w[((w>>k)&1==1)&((w>>(k+2))&1==0)]
            rows = cols^(5<<k)
            hop[rows,cols] = 1.-2*((cols>>(k+1))&1)
    return H,hop

def advance(x,L,active,tol):
    # Matrix or vector columns in the local polynomial basis.
    H,B = operators(L,active)
    dim = len(H)
    init = x.shape
    def rhs(t,u):
        a = omega*t
        phase = np.exp(2j*np.sin(a/2)**2*np.cos(a))
        w = u.reshape(6,dim,-1).transpose(1,0,2).reshape(dim,-1)
        p,q = phase*(B@w),phase.conjugate()*(B.T@w)
        out = (H[:,None]*w-p-q).reshape(dim,6,-1).transpose(1,0,2)
        J = (1j*(p-q)).reshape(dim,6,-1).transpose(1,0,2)
        for k,i,j in adds:
            if i in (1,2):
                out[k] += np.exp(1j*harmonics[i-1]*a)*J[j]
        return (-1j*out).ravel()
    sol = solve_ivp(rhs,[0,T],x.ravel(),method="DOP853",rtol=tol,
                    atol=.01*tol,t_eval=[T])
    assert sol.success
    return sol.y[:,0].reshape(init)

def ground():
    # Direct diagonalization only on the 2-site, 2-electron subspace.
    H,B = operators(2,[0])
    ix = [v for v in range(16) if v.bit_count()==2]
    b = np.zeros(16,complex)
    b[ix] = np.linalg.eigh((np.diag(H)-B-B.T)[np.ix_(ix,ix)])[1][:,0]
    return b

def local(tol):
    x = np.zeros((6,16,16),complex)
    x[0] = np.eye(16)
    return advance(x,2,[0],tol)

def tensors(G):
    a = (G@ground()).reshape(6,4,4)
    # Expand G=sum_beta E_beta tensor R_beta on an intercell link.
    right = G.reshape(6,4,4,4,4).transpose(0,1,3,2,4).reshape(6,16,4,4)
    left = np.zeros_like(right)
    left[0] = np.eye(16).reshape(16,4,4)
    end = np.zeros((6,1,4,4),complex)
    end[0,0] = np.diag(np.exp(-1j*T*U*np.diag(D)))
    def cell(R,L):
        w = np.zeros((6,R.shape[1],L.shape[1],4,4),complex)
        for k,i,j in adds:
            w[k] += (R[i]@a[j])[:,None]@L[0].transpose(0,2,1)[None,:]
        u = w.reshape(6,-1,16)
        v = np.zeros_like(u)
        for k,i,j in adds:
            v[k] += u[j]@G[i].T
        A = v.reshape(6,R.shape[1],L.shape[1],16)
        # Matrix T[physical, previous power and bond, next power and bond].
        Tcell = np.zeros((16,6,R.shape[1],6,L.shape[1]),complex)
        for k,i,j in adds:
            Tcell[:,i,:,k,:] = A[j].transpose(2,0,1)
        return Tcell.reshape(16,6*R.shape[1],6*L.shape[1])
    return cell(end,left),cell(right,left),cell(right,end)

def chain(G,lengths):
    A,B,C = tensors(G)
    env = np.zeros((6,6),complex)
    env[0,0] = 1.
    def push(E,M):
        return np.sum(M.conj().transpose(0,2,1)@(E@M),axis=0)
    env = push(env,A)
    result = {}
    for n in range(2,max(lengths)//2+1):
        if 2*n in lengths:
            result[2*n] = push(env,C)
        if 2*n<max(lengths):
            env = push(env,B)
    return result

def direct4(tol):
    # Conventional whole-chain integration with the simultaneous bond sums.
    x = np.zeros((6,256),complex)
    x[0] = np.kron(ground(),ground())
    for a in ([0,2],[1],[0,2]):
        x = advance(x,4,a,tol)
    return x.conj()@x.T

def obs(E):
    # Quadrature minimum shifts, normal cross covariance and number covariance.
    vals = []
    assert abs(E[0,0]-1)<2.e-7
    for i in (1,2):
        vals.append(E[i,i].real-abs(E[0,i])**2-abs(2*E[0,2*i+1]-E[0,i]**2))
    vals.append(abs(E[1,2]-E[1,0]*E[0,2]))
    vals.append((E[4,4]-E[1,1]*E[2,2]).real)
    return np.array(vals)

def main():
    Ns = (4,8,16,20,22,24,26,32,64,128)
    rough = chain(local(1.e-9),Ns)
    fine = chain(local(1.e-11),Ns)
    whole = direct4(2.e-11)
    err = np.max(abs(whole-fine[4]))
    assert err<1.e-8
    print("whole-chain versus local 4-site Gram max error %.2g" % err)
    print("L minvar1 minvar2 normal12 number12 rel-change")
    for n in Ns:
        fn = obs(fine[n])
        rel = max(abs(obs(rough[n])-fn)/(1.+abs(fn)))
        assert rel<1.e-6 and fn[1] < -0.8 and fn[3]>0
        print(n,*["%.7g"%v for v in fn],"%.2g"%rel)

    def recombine(E):
        a,b = E[0,1],E[0,2]
        return np.array([E[1,1]-abs(a)**2,E[2,2]-abs(b)**2,2*E[0,3]-a*a,
                         2*E[0,5]-b*b,E[1,2]-a.conjugate()*b])
    # Predict large sizes from the short-chain cumulants alone.
    from math import comb
    c20,c22 = (recombine(fine[n]) for n in (20,22))
    vals = np.array([obs(fine[n])[3] for n in (20,22,24,26)])
    for n in (32,64,128):
        t = (n-20)//2
        predicted = c20+t*(c22-c20)
        assert max(abs(recombine(fine[n])-predicted)) < 1.e-5
        cov = sum(comb(t,k)*np.diff(vals,k)[0] for k in range(4))
        assert abs(cov-obs(fine[n])[3]) < 1.e-3
    print("finite-cone interpolation passed through 128 sites")

if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
