"""Integer checks of the finite constants in MIXTURE.md (Python 3)."""
from collections import defaultdict


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


# Direct periodic geometry and signed length-2 and length-4 return counts.
L = 16
V = L*L
sites = range(V)


def shift(x, a, b):
    i, j = divmod(x, L)
    return L*((i+a) % L) + (j+b) % L


def distance2(x, y):
    i, j = divmod(x, L)
    k, l = divmod(y, L)
    a, b = abs(i-k), abs(j-l)
    return min(a, L-a)**2 + min(b, L-b)**2


steps = [(1,0,1), (-1,0,1), (0,1,-1), (0,-1,-1)]
D = [[(shift(x,a,b), s) for a,b,s in steps] for x in sites]
M = [[int(8*distance2(x,y) >= L*L) for y in sites] for x in sites]
m = sum(M[0])
check(m == 159 and all(sum(row) == m for row in M), "annulus")
trace2 = trace4 = 0
for x in sites:
    row = defaultdict(int)
    for y, a in D[x]:
        check((x,a) in D[y], "symmetry")
        for z, b in D[y]:
            row[z] += a*b
    trace2 += row[x]
    trace4 += sum(t*t for t in row.values())
check((trace2, trace4) == (1024, 9216), "traces")

# Nonsymmetric integer rank-one inputs test the placement of transposes.
# For A=u v^T and B=w z^T the four products are separable in x and y.
u, v, w, z = [[((i*i + h*i) % (11+h)) - 6 for i in sites] for h in range(1,5)]


def apply_D(f):
    return [sum(s*f[j] for j,s in row) for row in D]


du, dv, dw, dz = map(apply_D, (u,v,w,z))
target = sum(u[x]*dw[x] for x in sites)*sum(v[y]*dz[y] for y in sites)
check(target != 0, "nonzero test")
for a,b,c,d in ((u,dw,v,dz), (u,dw,dv,z), (du,w,dv,z), (du,w,v,dz)):
    full = signed = far = 0
    for x in sites:
        for y in sites:
            p = a[x]*b[x]*c[y]*d[y]
            full += p
            signed += (2*M[x][y]-1)*p
            far += M[x][y]*p
    check(full == target and 2*far == full+signed, "mask split")

# Verify (3v + sqrt(u*w))/(32 V m) < cutoff / 10^9 with integer arithmetic.
check(112*V - 112**2 == 63*V, "centered trace")
den = 32*V*m
for label, u, v, w, cutoff in (
    ("ensemble", 63, trace2//4, trace4//4, 882122),
    ("two-state coefficient", 224, trace2, trace4, 3461574),
):
    margin = cutoff*den - 3*v*10**9
    check(margin > 0 and margin**2 > u*w*10**18, label)
    print(f"{label} < {cutoff}/1000000000")
check(882122 < 10**6, "H2 threshold")
check(8**2 < 9*14, "two-state improvement")
print(f"m={m}, tr(D^2)={trace2}, tr(D^4)={trace4}, denominator={den}")
