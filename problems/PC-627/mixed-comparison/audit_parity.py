"""Independent checks via the exact even-subgraph expansion. Python 3.10+."""
from itertools import product
from math import prod
from decimal import Decimal as D, localcontext


def verify(condition, label):
    if not condition:
        raise ValueError(label)


def torus(sides, J):
    sites = tuple(product(*(range(k) for k in sides)))
    n = len(sites)
    ids = range(n)

    def shift(x, direction):
        return sites.index(tuple((a+b) % k for a,b,k in zip(sites[x], direction, sides)))

    neighbours = [(tuple(int(i==d) for i in range(len(sides))), j) for d,j in enumerate(J)]
    edges = [(i,shift(i,d),j) for i in ids for d,j in neighbours]
    bonds = [(a+b,j) for a,b,j in edges if a*b==0]
    masks = [[(1<<i)^(1<<j) for j in ids] for i in ids]
    lastP = lastU = None
    trials = 0
    nonzero = 0
    for r, den in ((1001,1000),(21,20),(9,8),(7,5),(2,1),(13,1)):
        # Each factor is (r^j + den^j) + (r^j - den^j)*spin_i*spin_j.
        # Also propagate 2*r*d/dr. Normalization cancels in the quotient.
        val = [1]+[0]*((1<<n)-1)
        derivative = [0]*(1<<n)
        for a,b,j in edges:
            pair = masks[a][b]
            u, v, k = r**j+den**j, r**j-den**j, 2*j*r**j
            derivative = [u*x+v*derivative[z^pair]+k*(val[z]+val[z^pair])
                          for z,x in enumerate(derivative)]
            val = [u*x+v*val[z^pair] for z,x in enumerate(val)]
        Z = val[0]
        row = [val[masks[0][i]] for i in ids]
        S = sum(row)
        P = [[0]*n for i in ids]
        R = [[0]*n for i in ids]
        for b,j in bonds:
            g = row[b]
            rho = [val[masks[b][i]] for i in ids]
            with localcontext() as ctx:
                ctx.prec = 100
                # Evaluate the aligned part with the square-root representation at 100-digit precision.
                a2 = D(Z*Z-g*g)/(4*Z*g)
                t = [1-((D(y)/x-D(g)/Z)/(2*a2)) for x,y in zip(row,rho)]
                verify(all(abs(z)<=1+D('1e-80') for z in t), 'projection')
                l = [max(D(0),1-z*z).sqrt() for z in t]
                al = D(0)
                for i,k in product(ids,repeat=2):
                    mask = masks[i][k]
                    cov = Z*val[mask^masks[0][b]]-g*val[mask]
                    lower = a2*(row[i]*row[k])*((t[i]-t[k])**2+(l[i]-l[k])**2)
                    remainder = (cov-lower)/(Z*Z)
                    verify(remainder >= D('-1e-42'), 'negative residual')
                    if i in (0,b) or k in (0,b):
                        verify(abs(remainder)<D('1e-42'),'contact')
                    nonzero += remainder > D('1e-30')
                    al += lower/(2*S*S)
                    P[i][k] += j*(row[i]*rho[k]+row[k]*rho[i])
                    R[i][k] += j*cov
                mean = sum(x*y for x,y in zip(l,row))/S
                verify(abs(al+a2*mean*mean-D(Z-g)/(Z+g))<D('1e-42'),'mean')
        for w in ids:
            target = masks[0][w]
            lhs = sum(R[i][shift(i,sites[w])] for i in ids)
            rhs = 2*(derivative[target]*Z-val[target]*derivative[0])
            verify(lhs==rhs,'thermal derivative')
        U = [[a-b for a,b in zip(p,q)] for p,q in zip(P,R)]
        if lastP:
            for before,after in ((lastP,P),(lastU,U)):
                verify(all(after[i][j]*old**2 >= before[i][j]*Z**2
                           for i,j in product(ids,repeat=2)),'monotonicity')
        lastP,lastU,old = P,U,Z
        for h in range(1,1<<n):
            H = [i for i in ids if h&(1<<i)]
            rows = [sum(q[i] for i in H) for q in R]
            a,b = sum(row[i] for i in H), sum(rows[i] for i in H)
            verify(all(2*a*f>=b*g for f,g in zip(rows,row)), 'prescribed row')
            trials += n
    verify(nonzero>0,'no residuals')
    print(sides, J, 'all subset-row inequalities', trials, 'positive residuals', nonzero)


if __name__=='__main__':
    torus((3,3),(1,7))
    torus((3,2,2),(1,2,4))
    torus((4,3),(5,3))
