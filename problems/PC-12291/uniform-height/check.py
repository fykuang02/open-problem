"""Integer proof for all branching factors. See README.md for the enclosures."""
from math import isqrt

S = 1 << 70


def up(a, b):
    return (a+b-1)//b


def interval(lo, hi):
    # hi = 0 means no upper bound. k is near the reciprocal midpoint.
    if not hi:
        return 2*lo, up(S, 2*lo)
    k = (2*lo*hi+(lo+hi)//2)//(lo+hi)
    return k, max(up(S*(k-lo), k*lo), up(S*(hi-k), k*hi))


def test(n, lo, k, delta, x, y, w):
    a = b = e = 0
    bits = bin(k)[3:]
    for j in range(1, n+1):
        # z Y_j, before translating by r to test the chromatic factor.
        c = (x*a-y*b)//S
        d = (x*b+y*a)//S
        E = 2+e+up(w*(1+isqrt(a*a+b*b)), S)
        if lo*S+c <= E and abs(d) <= E:
            return False
        if j == n:
            return True
        # V approximates z(Y_j-1).
        c -= x
        d -= y
        E = 2+e+up(w*(1+isqrt((a-S)**2+b*b)), S)
        if lo*S+c <= E and abs(d) <= E:
            return False
        # At small singletons evaluate the rational power directly.
        R = k*S+c
        N = R*R+d*d
        if not N:
            return False
        if not delta and k<=6:
            m = isqrt(N)-E
            if m<=0:
                return False
            aa,bb = R,-d
            for _ in range(k-1):
                aa,bb = R*aa+d*bb, R*bb-d*aa
            numer = (k*S)**k*S
            den = N**k
            a,b = aa*numer//den, bb*numer//den
            e = 2+up(k*E*numer,m**(k+1))
            if e > 100*S:
                return False
            continue
        # Enclose the logarithmic changes in the power, keeping
        # a separate budget for truncated binary exponentiation.
        h = isqrt(N)//k
        if delta:
            U = 1+isqrt(c*c+d*d)
            h -= up(delta*U,S)
            V = S-up(U,lo)
            if V <= 0:
                return False
            log_t = up(delta*U*U,2*V*V)
        else:
            log_t = 0
        h -= up(E,lo)
        if h <= 0:
            return False
        err = up(E*S,h)+log_t+4096*k
        if err >= S:
            return False
        A, B = k*S*S*R//N, -k*S*S*d//N
        if max(abs(A),abs(B)) < S//1024:
            return False
        a,b = A,B
        for bit in bits:
            a,b = (a*a-b*b)//S, (2*a*b)//S
            if max(abs(a),abs(b)) < S//1024:
                return False
            if bit == '1':
                a,b = (a*A-b*B)//S, (a*B+b*A)//S
                if max(abs(a),abs(b)) < S//1024:
                    return False
        e = up((1+isqrt(a*a+b*b))*err,S-err)
        if e > 100*S:
            return False


def run(n, lo, hi):
    stack = [(lo, hi, sign, 0, 0) for sign in (-1,1)]
    cells = depth = largest = 0
    while stack:
        l, h, s, j, i = stack.pop()
        k, delta = interval(l,h)
        p, q = 2*i+1, 2 << j
        x = s*(q*q-p*p)*S//(q*q+p*p)
        y = 2*p*q*S//(q*q+p*p)
        w = 2+up(S,1<<j)
        if test(n,l,k,delta,x,y,w):
            cells += 1
            depth = max(depth,j)
            largest = max(largest,k)
        elif delta > w:
            split = min(k,h-1) if h else k
            assert split >= l and (not h or split < h)
            stack.extend([(l,split,s,j,i), (split+1,h,s,j,i)])
        else:
            assert j < 48, (l,h,s,j,i)
            stack.extend([(l,h,s,j+1,2*i), (l,h,s,j+1,2*i+1)])
    print("branching",lo,"to",hi or "infinity","heights 1 to",n,
          "cells",cells,"depth",depth,"largest center",largest,flush=True)


if __name__ == '__main__':
    run(96, 2, 2)
    run(72, 3, 3)
    run(64, 4, 4)
    run(36, 5, 0)
