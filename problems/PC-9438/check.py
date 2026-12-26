"""Independent spatial and temporal contractions for PC-9438."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np

rng = np.random.default_rng(9438)
def tensor(*items):
    out = np.array([[1.]])
    for a in items:
        out = np.kron(out, a)
    return out

def rot():
    x, y, u, v = rng.normal(size=4)
    return np.array([[x+1j*y, u+1j*v], [-u+1j*v, x-1j*y]]) / np.linalg.norm([x,y,u,v])

def gate(delta):
    c, s = np.sin(2*delta), 1j*np.cos(2*delta)
    return np.array([[1,0,0,0],[0,c,s,0],[0,s,c,0],[0,0,0,1]],complex)

def word(n, delta, random):
    mats = []
    for bond in range(2*n):
        mat = gate(delta if bond in (0, 2*n-2) else 0)
        if random:
            mat = mat @ tensor(rot(),rot())
        mats.append(mat)
    return mats

def space(mats,t):
    d = 4**t
    sh = np.arange(d).reshape([2]*(2*t)).transpose([2*t-1]+list(range(2*t-1))).ravel()
    R = np.eye(d)[sh]
    S = R @ R
    P = sum(np.linalg.matrix_power(S,j) for j in range(t))/t
    A = np.eye(d)
    for i, g in enumerate(mats):
        D = g.reshape(2,2,2,2).transpose(3,1,2,0).reshape(4,4)
        L = tensor(*([D]*t))
        if i%2:
            L = R@L@R.T
        A = L @ A
    B = A.conj().T @ A
    assert np.max(np.abs(P@A-A@P))<1.e-10
    h = np.trace(B).real/d
    proj = np.trace(P@B).real/np.trace(P)
    assert proj >= 0
    return h,proj

def physical(mats):
    d = 2**(len(mats)-1)
    even = tensor(*mats[::2],np.eye(2))
    odd = tensor(np.eye(2),*mats[1::2])
    full = (odd@even).reshape(2,d,2,2,d,2)
    return full.transpose(0,2,3,5,1,4).reshape(16,d,d)/2

def apply(ks,op):
    return (ks@op@ks.conj().transpose(0,2,1)).sum(0)

def longitudinal(j,N):
    return tensor(np.eye(2**(j-1)),np.diag([1,-1]),np.eye(2**(N-j)))

def main():
    for random in (False,True):
        mats = word(2,0.18,random)
        ks = physical(mats)
        sup = sum(tensor(k,k.conj()) for k in ks)
        errs = []
        for t in range(1,5):
            h,_ = space(mats,t)
            errs.append(abs(h-np.trace(np.linalg.matrix_power(sup,t))))
        print(f"n=2 random={random} t=1..4 max channel-trace error {max(errs):.3g}")
        assert max(errs)<1e-10
    for n in (2,3,4):
        M = 2*n-2
        for delta in (0.005,0.18):
            ks = physical(word(n,delta,False))
            cycle = [1]+list(range(2,M+1,2))+list(range(M-1,1,-2))
            r = np.sin(2*delta)**2
            err = 0.
            for src,dst in zip(cycle,cycle[1:]+cycle[:1]):
                observed = apply(ks,longitudinal(src,M+1))
                expected = (r if src in (1,M) else 1.)*longitudinal(dst,M+1)
                err = max(err,np.abs(observed-expected).max())
            print(f"n={n} delta={delta} cycle radius={r**(1/(n-1)):.8f} max map error={err:.3g}")
            assert err<1e-11
    for n in (2,3,7):
        for t in range(1,5):
            h,H = space(word(n,.005,False),t)
            assert abs(h-H)<2*t*((1+8*.005)**4/2)**t
    print("Clean twist bounds passed for n=2,3,7 and t=1..4")
if __name__ == "__main__":
    main()
