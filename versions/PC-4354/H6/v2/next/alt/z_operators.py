"""Exact Z terms on the six spatial orbitals, using the H6 v1 checker."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'submission'))
from verify_six import I, D, MASKS, NEIGHBORS, combine, product, hop, parity, bond, shell

def ann(j):
    # For j=D the mode denotes sqrt(20) d after similarity.
    return {(i ^ (1 << j), i): (-1)**((i % (1 << j)).bit_count()) * (20 if j==D else 1)
            for i in MASKS if i & (1 << j)}

def adjoint(m):
    # The conjugate transpose in original physical coordinates.
    out = {}
    for (i,j),v in m.items():
        t,r = divmod(v * 20**(i >> D), 20**(j >> D))
        if r:
            raise ArithmeticError('Nonintegral physical transpose')
        out[j,i]=t
    return out

def fields():
    # Each summand is (coefficient, spin-s annihilator, spin-t even factor).
    a = ann(0)
    q = parity(0)
    U = combine(*[(1,ann(i)) for i in NEIGHBORS])
    E2 = combine((4,a),(1,ann(D)))
    nU = product(adjoint(U),U)
    F = combine((2,product(adjoint(U),a)),(-2,product(adjoint(a),U)))
    comm = combine((-16,hop(0,0)),(4,nU),(-2,shell(0)))
    Z = [(1,a,comm),(2,U,F),(1,E2,q)]
    EX = []
    for i in NEIGHBORS:
        b,r = ann(i),parity(i)
        EX.append((1,b,r))
        Z.append((-8,product(r,a),bond(0,i)))
        Z.append((4,b,product(q,r)))
    return [(1,E2,I)], EX, Z

def residual(alpha,beta):
    """Tensor terms of -8 S^(-1) (alpha O_1 + beta O_2) S.

    O_1 and O_2 are the unscaled signed local representatives of
    nu(e^2 z) and nu(e x z), z = (4x+e)y.
    """
    E2,EX,Z = fields()
    out = []
    for coeff,first in ((alpha,E2),(beta,EX)):
        if coeff == 0:
            continue
        for c,p,q in first:
            pt,qt = adjoint(p),adjoint(q)
            for d,r,s in Z:
                # Take A^dagger Z - Z A^dagger, its physical transpose
                # and both spin choices. Each contribution has weight 1/4.
                for sign,M,N in ((1,product(pt,r),product(qt,s)),(-1,product(r,pt),product(s,qt))):
                    if not M or not N:
                        continue
                    k = -2 * coeff*c*d*sign
                    for i,j in ((M,N),(adjoint(M),adjoint(N))):
                        out.extend([(k,i,j),(k,j,i)])
    return out
