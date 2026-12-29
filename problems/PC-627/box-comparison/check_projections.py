"""Exact finite tests of the projection, filter and interval identities.
No asymptotic constants are fitted by these tests.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def verify(condition):
    if not condition:
        raise ArithmeticError("failed projection identity")


def torus():
    shape = (3, 2, 2)
    sites = list(product(*(range(n) for n in shape)))
    size = len(sites)
    def move(k, axis, amount):
        return sites.index(tuple((x+amount*(i == axis)) % shape[i]
                                 for i, x in enumerate(sites[k])))
    edges = [(x, move(x, i, 1), i) for i in range(3) for x in range(size)]
    z = 0
    g = [[0]*size for _ in sites]
    m = [[[0]*size for _ in sites] for _ in range(2)]
    e = [0, 0]
    derivative = [0]*size
    for spin in product((-1, 1), repeat=size):
        # Each undirected bond is counted once per positive translate.
        # The short torus axes have two parallel bonds.
        # The equal-weight insertion differentiates along (1,1,1) at
        # this point. The fixed-ray derivative is tested in audit_levels.py.
        weight = prod((2, 3, 4)[i] for x, y, i in edges if spin[x] == spin[y])
        z += weight
        energies = [spin[0]*(spin[move(0,i,1)]+spin[move(0,i,-1)]) for i in range(3)]
        obs = [sum(energies), 4*energies[0]-3*energies[1]-energies[2]]
        total = 2*sum(spin[x]*spin[y] for x, y, _ in edges)
        for h in range(2):
            e[h] += weight*obs[h]
        for i in range(size):
            derivative[i] += weight*total*spin[0]*spin[i]
            for j in range(size):
                w = weight*spin[i]*spin[j]
                g[i][j] += w
                for h in range(2):
                    m[h][i][j] += w*obs[h]
    matrices = [[[z*m[h][a][b]-g[a][b]*e[h] for b in range(size)]
                 for a in range(size)] for h in range(2)]
    q = matrices[0]
    verify(min(map(min,q)) >= 0)
    verify(min(map(min,matrices[1])) < 0 < max(map(max,matrices[1])))
    def disp(b, a):
        return sites.index(tuple((y-x) % n for x, y, n in zip(sites[a], sites[b], shape)))
    # Direct derivative of a pair equals the translated fixed-energy sum.
    dist = [sum(q[a][b] for a,b in product(range(size), repeat=2)
                if disp(b,a) == k) for k in range(size)]
    verify(dist == [z*derivative[k]-size*e[0]*g[0][k] for k in range(size)])
    p = [F(x, sum(g[0])) for x in g[0]]
    mass = sum(map(sum,q))
    Q = [[F(x,mass) for x in row] for row in q]
    r = [2*sum(row)-u for row,u in zip(Q,p)]
    verify(sum(r)==1 and min(r)>=0)
    def kernel(axis, c, i, j):
        return F(1) if sites[i][axis]==sites[j][axis] else c
    tests = 0
    # On the length two or three circle, exp(-dist/l) has only two values.
    for k,c in product(range(3), (F(1,8),F(1,3),F(2,3),F(9,10))):
        f = [[kernel(k,c,i,j) for j in range(size)] for i in range(size)]
        pf = [sum(v*w for v,w in zip(row,p)) for row in f]
        observed = sum(Q[i][j]*f[i][j] for i,j in product(range(size),repeat=2))
        verify(observed == sum(F(y,mass)*w for y,w in zip(dist,f[0])))
        verify(0 <= observed <= sum(v*w for v,w in zip(pf,r)) <= pf[0])
        # Exact retained cross term before throwing away the strip errors.
        rows = []
        inner = []
        for i in range(size):
            rows.append([Q[i][j]*f[i][j] for j in range(size)])
            inner.append([((p[i]*r[j]+p[j]*r[i])/2-Q[i][j])*f[i][j]
                          for j in range(size)])
        def subset(values):
            result = [F(0)]
            for v in values:
                result.extend([u+v for u in result])
            return result
        data = [subset(v) for v in rows]
        gram = [subset(v) for v in inner]
        ps, rs = subset(p), subset(r)
        conv = subset([u*v for u,v in zip(r,pf)])
        allmask = (1<<size)-1
        for U in range(1,allmask):
            T = U ^ allmask
            ids = [a for a in range(size) if (U>>a)&1]
            cross = 2*sum(data[a][T] for a in ids)
            ip = sum(gram[a][T] for a in ids)
            verify(ip**2 <= ps[U]*rs[U]*ps[T]*rs[T])
            verify(cross+2*ip >= conv[U]-ps[U]*rs[U])
            verify(sum(data[a][U] for a in ids) >= 0)
            tests += 1
    print("displacement identities",len(dist),"filter subset checks",tests)
    return sites, matrices, disp


def projections(sites, matrices, disp):
    # Exact roots of unity for a padded cyclic height group of order eight.
    mod, N = 65537, 8
    root = pow(3,(mod-1)//N,mod)
    verify(pow(root,N//2,mod)==mod-1)
    w = [pow(root,i,mod) for i in range(N)]
    total = bad = 0
    for i,j in product(range(3),repeat=2):
        weights = [[(1+a+3*b+a*b+b*b+5*a*a)%13 for b in range(N)] for a in range(N)]
        spec = [[sum(weights[a][b]*w[(-u*a-v*b)%N] for a,b in
                     product(range(N),repeat=2))*pow(N*N,-1,mod)%mod
                 for v in range(N)] for u in range(N)]
        verify((sum(sum(x*x for x in row) for row in weights) -
                N*N*sum(spec[u][v]*spec[-u][-v] for u,v in
                        product(range(N), repeat=2))) % mod == 0)
        for mat in matrices:
            for z in (1,3,5,8,10):
                direct = good = wrong = 0
                for a,b in product(range(len(sites)),repeat=2):
                    value = mat[disp(a,z)][disp(b,z)]
                    x = sites[a][i]-sites[z][i]
                    y = sites[b][j]-sites[z][j]
                    direct += value*weights[x%N][y%N]
                    # z has the sum of the two negated frequencies.
                    good += value*sum(spec[u][v]*w[(u*x+v*y)%N] for u,v in
                                      product(range(N),repeat=2))
                    wrong += value*weights[x%N][(y+2*sites[z][j])%N]
                verify((direct-good)%mod==0)
                changed = (direct-wrong)%mod != 0
                verify(changed == (sites[z][j] != 0))
                bad += changed
                total += 1
    verify((total, bad) == (90, 48))
    print("joint height projections",total,"wrong phase rejections",bad)


def bands():
    count = 0
    for M,S,k in product((2,7,30,1000),(1,3,14,250,8000),range(1,12)):
        def weight(t):
            return F(t)/(M*M+t*t)
        for u in (F(S,k),F(S*k),F(S),F(S*(1+k),2)):
            verify(k*weight(u) >= weight(S))
            count += 1
    print("band kernel comparisons",count)


if __name__ == "__main__":
    projections(*torus())
    bands()
