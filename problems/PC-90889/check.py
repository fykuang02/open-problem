"""Check algebraic steps for the unrefreshed ECMC estimate."""
import numpy as np

rng = np.random.default_rng(90889)

def near(a, b):
    if not np.allclose(a, b, rtol=1e-10, atol=1e-10):
        raise AssertionError((a, b))

for n in (3, 4, 5, 8, 11, 16, 25, 37):
    p = np.eye(n)-1/n
    v = np.eye(n)-np.roll(np.eye(n), 1, axis=0)
    k = v @ v.T
    w = np.linalg.pinv(k) @ v
    near(w-np.roll(w, 1, axis=1), p)
    near(v.T @ w, p)
    arcs = 0
    for it in range(4):
        x = p @ rng.normal(size=n)
        f = rng.normal(size=n)+1j*rng.normal(size=n)
        a = rng.normal(size=n)
        z = p @ rng.normal(size=n)
        H = rng.normal(size=(n,n))
        H = p @ (H+H.T) @ p/2
        mask = (k < 0)
        rates = np.maximum(x[:, None]-x, 0)*mask
        q = rates - np.diag(rates.sum(axis=1))
        mult = -(k@x)*a*abs(f)**2 - 2*a*np.real(f.conj()*(q@f))
        src = ((a[:,None]-a)*rates.T*abs(f[:,None])**2
               + a[:,None]*rates*abs(f[:,None]-f)**2)
        near(mult.sum(), src.sum())
        h = -np.diag(H)+(k@x)*z+q.T@z
        d = v.T@x
        near(h.sum(), -np.trace(H)+(k@x)@z)
        for left in range(n):
            order = (left+np.arange(n))%n
            for length in range(1,n+1):
                I = order[:length]
                F = w[:,I]@v[:,I].T
                l, r = (left-1)%n, I[-1]
                G = p[:,I]@p[:,I].T+np.outer(w[:,l],p[:,left])-np.outer(w[:,r],p[:,(r+1)%n])
                near(F, G)
                div = (k@x)@(F@z) - np.trace(F@H)
                b = div + w[:,l]@H[:,left]-w[:,r]@H[:,(r+1)%n]
                near(b, -(np.diag(H)[I]).sum() + d[I]@(v[:,I].T@z))
                bd = max(0,d[l])*(v[:,l]@z) - max(0,d[r])*(v[:,r]@z)
                near(h[I].sum(), b+bd)
                # Oscillation bound with s = 0.2, independent amplitude scale.
                e = I[:-1]
                middle = (abs(d[e]) >= 0.2/length) & (abs(d[e]) <= 0.2*length)
                delta = abs(np.diff(f[I]))
                vb = np.sum((abs(f[I[:-1]])+abs(f[I[1:]]))*delta*middle)
                zb = np.sum(delta**2*(~middle))
                osc = abs(f[I,None]-f[None,I]).max()
                assert osc**2 <= 32*(vb+length*zb) + 1e-11
                arcs += 1
            blocks = [order]
            pairing = 0j
            while max(map(len,blocks))>1:
                next_blocks = []
                change = 0
                for B in blocks:
                    for I in np.array_split(B,min(2,len(B))):
                        diff = f[I].mean()-f[B].mean()
                        pairing += diff*h[I].sum()
                        change += abs(diff)**2
                        next_blocks.append(I)
                V = np.sum(abs(v.T@f)*(abs(f)+abs(np.roll(f,-1))))
                assert change <= 4*V + 1e-11
                blocks = next_blocks
            near(pairing,(f-f.mean())@h)
    print(f'n={n:2d}   arcs={arcs:4d}   dyadic pairings={4*n:3d}   OK')
