"""Exact local checks on the free 2x2x2 cube. No fit or exponent estimate."""
from fractions import Fraction as F
from math import prod, factorial


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def subsets(s):
    t = s
    while True:
        yield t
        if not t:
            break
        t = (t-1) & s


V = range(8)
full = 255
edges = [(x, x ^ (1 << i), i) for i in range(3) for x in V if not x & (1 << i)]
# e^K, so replacing a negative spin product by a positive one costs e^(2K).
k = (F(6, 5), F(5, 4), F(4, 3))
v = [u*u-1 for u in k]
p = [b/(1+b) for b in v]
tanh = [b/(2+b) for b in v]

# z[s] is the empty-source current sum, equal to the normalized spin sum.
# row[s,a] sums the two-source weights for a fixed root and every possible sink.
z, row, g = {}, {}, {}
E0, EX = [0]*3, [0]*3
for s in range(256):
    nodes = [x for x in V if s >> x & 1]
    bonds = [(a,b,i) for a,b,i in edges if s >> a & 1 and s >> b & 1]
    W = 0
    correlations = {a:0 for a in nodes}
    for bits in subsets(s):
        sign = [1-2*((bits >> x) & 1) for x in V]
        en = [0,0,0]
        for a,b,i in bonds:
            en[i] += sign[a]*sign[b]
        w = prod(u**e for u,e in zip(k,en))/2**len(nodes)
        W += w
        total = sum(sign[a] for a in nodes)
        for a in nodes:
            correlations[a] += w*sign[a]*total
        if s == full:
            for i in range(3):
                E0[i] += w*en[i]
                EX[i] += w*en[i]*sign[0]*total
        if s & 1:
            for b in nodes:
                g[s,b] = g.get((s,b),0) + w*sign[0]*sign[b]
    z[s] = W
    for a in nodes:
        row[s,a] = correlations[a]
        if s & 1:
            g[s,a] /= W

chi = row[full,0]/z[full]
deriv = [(EX[i]-chi*E0[i])/z[full] for i in range(3)]
print("spin sum chi",chi)
print("spin derivatives",*deriv)
# Recover connected two-current weights by splitting off the root component.
# On its complement both source sets are empty.
connected = {}
for s in range(1,256,2):
    c = row[s,0]*z[s]
    for a in subsets(s ^ 1):
        t = a | 1
        if t != s:
            c -= connected[t]*z[s ^ t]**2
    require(c >= 0, "negative component mass")
    connected[s] = c
size = sum(c*s.bit_count()*z[full ^ s]**2 for s,c in connected.items())
require(size == row[full,0]**2, "mean cluster size")
for i in range(3):
    b = 1 << i
    sep = sum(c*row[full ^ s,b]*z[full ^ s] for s,c in connected.items()
              if not (s >> b & 1))
    A = sep/row[full,0]**2
    # One neighbour per direction on this cube, two on the infinite lattice.
    require(0 < A < 1 and deriv[i] == chi**2*A, "current response")
    require(deriv[i] != 2*chi**2*A, "wrong multiplicity passed")
print("PASS current cluster size, three disconnection identities and multiplicity controls")

# Cooling at fixed susceptibility. Flag a common coordinate of both sinks.
for i in range(3):
    flag = 1 << i
    plane = sum(g[full,x] for x in V if not (x & flag))
    # Direct spin derivatives of the i-plane susceptibility.
    m = [0]*3
    for bits in range(256):
        sign = [1-2*((bits >> x) & 1) for x in V]
        en = [0]*3
        for a,b,j in edges:
            en[j] += sign[a]*sign[b]
        w = prod(u**e for u,e in zip(k,en))/256
        ins = sign[0]*sum(sign[y] for y in V if not (y & flag))
        for j in range(3):
            m[j] += w*en[j]*(ins-plane)
    # Möbius inversion with a specified sink coordinate in the root component.
    conn = {}
    for s in range(1,256,2):
        for h in (0,flag):
            c = z[s]**2*sum(g[s,y] for y in V if s>>y & 1 and (y & flag)==h)
            for a in subsets(s ^ 1):
                t = a | 1
                if t != s:
                    c -= conn[t,h]*z[s ^ t]**2
            require(c>=0, "restricted source weight")
            conn[s,h] = c
    for j in range(3):
        b = 1 << j
        joint = 0
        for s in range(1,256,2):
            if s >> b & 1:
                continue
            other = full ^ s
            # Translate b to zero to use the table of rooted correlations.
            shifted = sum(1 << (x ^ b) for x in V if other >> x & 1)
            joint += z[other]**2 * sum(conn[s,y & flag]*g[shifted,y ^ b]
                                      for y in V if other >> y & 1)
        require(m[j]/z[full] == joint/z[full]**2, "plane derivative")
print("PASS all nine plane derivatives via separated currents with aligned sinks")

cuts = 0
for s in range(1,full,2):
    exits = []
    for a,b,i in edges:
        if not (s >> a & 1):
            a,b = b,a
        if (s >> a & 1) and not (s >> b & 1):
            exits.append((b, g[s,a]*tanh[i]))
    for target in V:
        # xor is a symmetry of the full weighted graph.
        bound = g.get((s,target),0) + sum(w*g[full,b ^ target] for b,w in exits)
        require(bound >= g[full,target], "first-exit inequality")
        cuts += 1
print("PASS first-exit tests including interior targets",cuts)

# Independent FK sum. Insertion = size of origin cluster.
Z = SZ = 0
n1,n2 = [0]*3,[0]*3
for mask in range(1 << len(edges)):
    cls = list(V)
    cnt = [0]*3
    for j,(a,b,i) in enumerate(edges):
        if mask >> j & 1:
            old,new = cls[b],cls[a]
            cls = [new if c == old else c for c in cls]
            cnt[i] += 1
    mass = prod(w**h for w,h in zip(v,cnt))*2**len(set(cls))
    size = cls.count(cls[0])
    Z += mass
    SZ += mass*size
    for i in range(3):
        n1[i] += cnt[i]*mass
        n2[i] += cnt[i]*mass*size
require(SZ/Z == chi, "FK mass")
for i in range(3):
    L = 2/p[i]*(n2[i]/SZ - n1[i]/Z)
    require(L*chi == deriv[i], "FK response")
print("PASS FK log response, 4096 bond configurations")
exp_partial = lambda x,n: sum(F(x)**j/factorial(j) for j in range(n+1))
require(1/exp_partial(5,9) < F(7,1000) and 1/exp_partial(F(1,4),4) < F(779,1000),
        "exponential bounds")
margin = 1-F(1,32)-F(1,1000)-F(1001,1000)*F(786,1000)-F(9,25)*F(501,1000)
require(margin>0 and F(25,16)**13>320,"annulus constants")
print("PASS annulus constants, conservative margin",margin)
