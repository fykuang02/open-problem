"""Integer complex-disk arithmetic, with coordinates in units of 1/S."""
from math import isqrt

S = 1 << 92


def ceildiv(a, b):
    return (a+b-1)//b


def prove(r, height, x, y, w):
    # z inside radius w about (x,y), |z|=1. y_1=0.
    a = b = e = 0
    for j in range(1, height+1):
        # F=1+z*y_j/r. Error from rounding each coordinate down is <2.
        c = S + (x*a-y*b)//(S*r)
        d = (x*b+y*a)//(S*r)
        R = 2+ceildiv(e*S+w*(isqrt(a*a+b*b)+1), S*r)
        if c <= R and abs(d) <= R:
            return False
        if j == height:
            return True
        # D=1+z*(y_j-1)/r
        c = S + (x*(a-S)-y*b)//(S*r)
        d = (x*b+y*(a-S))//(S*r)
        R = 2+ceildiv(e*S+w*(isqrt((a-S)**2+b*b)+1), S*r)
        m = isqrt(c*c+d*d)-R
        if m <= 0:
            return False
        norm = c*c+d*d
        # Inverse power of the center via exact Gaussian integers.
        if r == 2:
            u, v = c*c-d*d, -2*c*d
        else:
            u, v = 1, 0
            for _ in range(r):
                u, v = u*c+v*d, v*c-u*d
        den = norm**r
        a, b = u*S**(r+1)//den, v*S**(r+1)//den
        e = 2+ceildiv(r*R*S**(r+1), m**(r+1))
        if e > 100*S:
            return False


def run(r, height):
    stack = [(s, 0, 0) for s in (-1, 1)]
    count = depth = 0
    while stack:
        s, k, j = stack.pop()
        # t in [k/2^j,(k+1)/2^j], midpoint p/q
        p, q = 2*k+1, 2 << j
        x = (s*(q*q-p*p)*S)//(q*q+p*p)
        y = (2*p*q*S)//(q*q+p*p)
        w = 2+ceildiv(S, 1 << j)
        if prove(r, height, x, y, w):
            count += 1
            depth = max(depth, j)
        else:
            assert j < 55, (s, k, j)
            stack.extend([(s, 2*k, j+1), (s, 2*k+1, j+1)])
    print('r', r, 'all heights through', height, 'upper half arcs', count, 'max depth', depth, flush=True)


if __name__ == '__main__':
    run(2, 64)
    run(3, 48)
    run(4, 40)
