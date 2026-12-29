"""Independent exact finite check of the signed mode argument.
2x2x8 periodic graph with parallel bonds on each length-two dimension.
No numerical estimate for any infinite-volume quantity is obtained here.
"""
from itertools import product
from math import ceil, log

L = 8
spins = list(product((-1, 1), repeat=4))
rows = range(16)
sites = range(4)


def require(x):
    if not x:
        raise RuntimeError("failed check")


def mul(A, B):
    BT = list(zip(*B))
    return [[sum(a*b for a, b in zip(row, col)) for col in BT] for row in A]


def trace(A, B):
    return sum(A[i][j]*B[j][i] for i, j in product(rows, repeat=2))


def mat(value):
    return [[value(s, t) for t in spins] for s in spins]


def had(A, B):
    return [[A[i][j]*B[i][j] for j in rows] for i in rows]


def physics(p, q, r):
    # Half of the layer log weight. Every aligned transverse pair
    # contributes twice on the 2x2 transverse torus.
    def D(s):
        return p**((s[0] == s[1])+(s[2] == s[3])) * q**((s[0] == s[2])+(s[1] == s[3]))
    T = mat(lambda s,t: D(s)*D(t)*r**sum(u == v for u,v in zip(s,t)))
    powers = [mat(lambda s,t: int(s == t))]
    for _ in range(L):
        powers.append(mul(T, powers[-1]))
    Z = sum(powers[L][i][i] for i in rows)

    def section(weights):
        def val(s, t, mask):
            return sum(weights[i]*s[i]*t[i^mask] for i in sites)
        # X_l, Y_l, B_l (edge at l -> l+1), S_l (spin sum).
        F = [mat(lambda s,t: val(s,s,1)), mat(lambda s,t: val(s,s,2)),
             mat(lambda s,t: val(s,t,0)), mat(lambda s,t: sum(weights[i]*s[i] for i in sites))]
        U = [had(T,f) for f in F]
        mean = [trace(u,powers[L-1]) for u in U]
        def cov(a,b,j):
            if j == 0:
                joint = trace(had(U[a], F[b]), powers[L-1])
            else:
                joint = trace(mul(U[a], powers[j-1]),mul(U[b], powers[L-1-j]))
            return Z*joint - mean[a]*mean[b]
        tab = {(a,b,j):cov(a,b,j) for a,b,j in product(sites, sites, range(L))}
        # E_z is twice the symmetric energy. Only the axial term has
        # two independent neighbours.
        shifts = [(0,0), (0,0), (-1,0)]
        def C(a,b,j):
            return sum(tab[a,b,(j+y-x)%L] for x in shifts[a] for y in shifts[b])
        axes = range(3)
        G = [[[C(a,b,j) for b in axes] for a in axes] for j in range(L)]
        for j in range(L):
            require(G[j] == G[-j] and G[j] == list(map(list,zip(*G[j]))))

        def minors(M):
            x,y,z = M[0][0],M[1][1],M[2][2]
            a,b,c = M[0][1],M[1][2],M[2][0]
            return (x,y,z,x*y-a*a,y*z-b*b,x*z-c*c,x*y*z+2*a*b*c-x*b*b-y*c*c-z*a*a)
        for j in range(2,L-1):
            require(min(minors(G[j])) >= 0)
        bad = int(min(minors(G[1])) < 0)
        total = reject = 0
        for h in product(range(-3,4),repeat=3):
            if h == (0,0,0):
                continue
            c = [sum(h[a]*h[b]*g[a][b] for a,b in product(axes,repeat=2)) for g in G]
            for m in range(4):
                cos = [1,0,-1,0]
                for d in range(1,6):
                    block = sum(c[(x-y)%L]*cos[m*(x-y)%4] for x,y in product(range(d),repeat=2))
                    long = d*(c[0]+2*sum(c[1:d]))
                    err = 2*abs(c[1])*(d-(d-1)*cos[m])
                    require(0 <= block <= long+err)
                    reject += block > long
                    total += 1
        # Independent DFT gradient check on a three-layer box padded
        # by one zero layer, all integer coefficients.
        S = [tab[3,3,j] for j in range(L)]
        fft = [sum(S[(x-y)%L]*[1,0,-1,0][m*(x-y)%4]
                   for x,y in product(range(3),repeat=2)) for m in range(4)]
        require(sum(fft) == 12*S[0])
        gradient = 2*fft[1]+4*fft[2]+2*fft[3]
        jumps = 4*(2*S[0]+4*(S[0]-S[1]))
        require(gradient == jumps and gradient != jumps-8*S[0])
        return total, bad, reject
    counts = [section(w) for w in [(1,1,1,1),(1,-1,1,-1),(1,1,0,0),(1,0,0,0),(1,-1,0,0)]]
    print("weights", p,q,r, "sections",len(counts), "axial checks",sum(n for n,_,_ in counts),
          "indefinite first separation",sum(b for _,b,_ in counts),
          "rejected uncorrected",sum(v for _,_,v in counts))


if __name__ == "__main__":
    for w in [(2,3,2),(3,2,5),(2,3,23)]:
        physics(*w)
    for s, length in [(2,1),(2,2),(7,3),(119,12),(10**8,10**4)]:
        T = ceil(100*length*log(2+s))
        # Two consecutive gaps of 2T, origin leftmost.
        d = 4*T/length
        require(202*log(2+s) < d <= 404*log(2+s))
    print("overcover cases",5)
