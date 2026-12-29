"""Exact phase audit. Run with the local NeuralHubbard root as the only argument.

Use the real tower a = sqrt(2), b = sqrt(2+a) and coefficients in (1,a,b,ab).
Exact sign tests descend by squaring only quantities with known signs.
The only machine-word products are the first Fourier sums, bounded by 4 L^2.
"""
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np


def check(ok):
    if not ok:
        raise ArithmeticError("failed phase certificate")


def combine(p, q, u=1, v=1):
    return tuple(u*x + v*y for x, y in zip(p, q))


def mul(p, q):
    x, y, z, w = p
    X, Y, Z, W = q
    m, n = z*Z + 2*w*W, z*W + w*Z
    return (x*X + 2*y*Y + 2*m + 2*n, x*Y + y*X + m + 2*n,
            x*Z + z*X + 2*y*W + 2*w*Y, x*W + y*Z + z*Y + w*X)


def sign2(x, y):
    # sign of x + y sqrt(2)
    if x*y < 0:
        x = x*(x*x - 2*y*y)
    else:
        x += y
    return (x > 0) - (x < 0)


def sign(p):
    x, y, z, w = p
    s, t = sign2(x, y), sign2(z, w)
    if s*t >= 0:
        return s or t
    # Opposite signs. Compare squared magnitudes in Q(sqrt(2)).
    m, n = z*z + 2*w*w, 2*z*w
    return s * sign2(x*x + 2*y*y - 2*m - 2*n, 2*x*y - m - 2*n)


def modes(data, L):
    # Twice the cosine for k*pi/8. Here 2cos(3*pi/8) = (a-1)b.
    t = np.array([(2,0,0,0), (0,0,1,0), (0,1,0,0), (0,0,-1,1),
                  (0,0,0,0), (0,0,1,-1), (0,-1,0,0), (0,0,-1,0)], np.int64)
    t = np.vstack((t, -t))
    x, y = np.indices((L,L)).reshape(2,-1)
    def transform(f, k):
        return (f @ t[k%16]).tolist(), (f @ t[(4-k)%16]).tolist()
    up, dn = np.split(np.unpackbits(data, axis=1).astype(np.int64), 2, axis=1)
    for a in (up, dn):
        check(a.shape == (8192,L*L) and (a.sum(1) == 7*L*L//16).all())
    # U=4VZ and W=2VC. The constant charge term has zero transform.
    return zip(*transform(up-dn, 7*x+8*y), *transform(up+dn, -2*x))


def audit(root, L, name, digest, counts, R15, power15, m):
    f = root/'weights'/f'tp0_L{L}_{name}_spins.npz'
    check(sha256(f.read_bytes()).hexdigest() == digest)
    with np.load(f, allow_pickle=False) as data:
        modes0 = modes(data['bits'], L)
    u = v = w = good_power = margin = mass = (0,0,0,0)
    positive = negative = aligned = 0
    for x, y, c, d in modes0:
        r, i = combine(mul(x,x), mul(y,y), 1,-1), combine(mul(x,y), mul(y,x))
        # Real and imaginary parts of conj(W) U^2.
        dot = combine(mul(c,r), mul(d,i))
        cross = combine(mul(c,i), mul(d,r), 1,-1)
        positive += sign(dot) > 0
        negative += sign(dot) < 0
        w0 = combine(mul(c,c), mul(d,d))
        if sign(combine(dot,cross)) > 0 and sign(combine(dot,cross,1,-1)) > 0:
            aligned += 1
            good_power = combine(good_power, w0)
        u = combine(u, dot)
        v = combine(v, combine(mul(r,r), mul(i,i)))
        w = combine(w, w0)
        if m is not None:
            # At scale 32V^2, the residual is 16V W - 3 U^2.
            l = 16*L*L
            j, k = combine(c,r,l,-3), combine(d,i,l,-3)
            err = combine(mul(j,j), mul(k,k))
            g = combine(w0, err, (10**9-m)*l*l, -10**9)
            h = 961 if sign(g) < 0 else 361
            margin = combine(margin,g,1,h)
            mass = combine(mass,w0,1,h*l*l)
    check((positive,negative,aligned) == counts)
    check(sign(w) > 0 and sign(v) > 0)
    for a, b, t in [(mul(u,u),mul(v,w),R15), (good_power,w,power15)]:
        check(sign(combine(a,b,10**15,-t)) > 0)
        check(sign(combine(a,b,10**15,-t-1)) < 0)
    if m is not None:
        # All allowed weights pass m/1e9. This endpoint choice fails (m+1)/1e9.
        check(sign(margin) > 0 and sign(combine(margin,mass,1,-1)) < 0)
    print(f.name, counts, 'floor(1e15 R)', R15, 'floor(1e15 aligned power share)',
          power15, 'floor(1e9 worst fixed fit)', m)


if __name__ == '__main__':
    root = Path(sys.argv[1])
    audit(root,16,'nngpeps','33378480512aeb99b25ba07c741527da1a9b94aa6b0aa8c003d0696021515256',
          (7887,303,6639),621207507319087,884991755628781,451013042)
    audit(root,32,'nngpeps','e31acc6b18d51cc64df53693f75644b5174be058bd68a25edac7474e3ffc2d41',
          (8189,3,8153),890262646349829,997944860608907,842753682)
    audit(root,16,'nngpeps_nv3','9c23a23050e36416e3fbcc6dbbfb01be11e23be6eee9ceb7c02250851cfde5de',
          (7931,261,6678),642462909331735,890856005763006,477268813)
    audit(root,16,'nnfpeps','61cd4a56f52b1ac98efb7eab8143124c4eef02dd58b94e5a8998c0f75218b183',
          (8068,124,7256),721979941954299,938080723058370,590279471)
    audit(root,32,'nnfpeps','581a611506649208067ba831cb4d5fa7d5ac7df85d374fd2a9ef3603fef8019c',
          (8071,121,7991),917270254603628,997344266586528,875704916)
    audit(root,32,'bcs','c8679772bee9b2a3479114584bb4ad90ea13c2a72bc6bfd8544ae68e71829b6d',
          (4589,3602,2386),17121035389945,317913820997213,None)
