"""Independent integer check of H15 stationarity witnesses, Python 3.10+.

python -IBSO audit_cones.py witness.bin.gz [--tables DIRECTORY]

Only parameter literals are read from the source files. No imports from the
original checkers. Assumes both certified open-strip energy estimates.
"""
import argparse
import ast
import gzip
from fractions import Fraction as F
from math import comb, factorial, isqrt
from pathlib import Path
from struct import iter_unpack


M = 10**6
U = 10**8
Q = 10**16


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def tables(directory):
    wanted = {'UNIFORM', 'ROWS'} | {'AX'+str(i) for i in range(13)} | {'MID'+str(i) for i in range(3)}
    values = {}
    for path in ('verify_station.py', 'verify_nambu.py'):
        for stmt in ast.parse((directory/path).read_text(encoding='utf8')).body:
            if isinstance(stmt, ast.Assign):
                name = stmt.targets[0]
                if isinstance(name, ast.Name) and name.id in wanted:
                    values[name.id] = ast.literal_eval(stmt.value)
    require(set(values) == wanted, 'parameters')
    return values


def angles(n):
    # Machin's identity with alternating arctangent bounds, then Taylor's
    # theorem at a rational angle in [0,pi/2]. Reflect to the entire grid.
    def at(q, count):
        return sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(count))

    lo = 16*at(5, 22) - 4*at(239, 23)
    hi = 16*at(5, 23) - 4*at(239, 22)
    pi0 = F(3141592653589793238462643, 10**24)
    require(pi0 < lo < hi < pi0 + F(1,10**24) and hi**2 < 10, 'pi')
    require(F(2**32, factorial(32)) + F(1,10**24) < F(1,2*Q), 'cosine remainder')
    half = []
    for j in range(n//2 + 1):
        t = pi0*j/n
        value = sum((-1)**k*t**(2*k)/factorial(2*k) for k in range(16))
        half.append((value*Q+F(1,2))//1)
    require(half[0] == Q and half[-1] == 0 and max(map(abs,half)) <= Q, 'range')
    grid = half + [-x for x in reversed(half[:-1])]
    return grid + grid[-2:0:-1]


def half_energy():
    # Integrate the square-root series with integer polynomial coefficients.
    # u=(A-10000*h^2)/B. The exact coefficient of u^j is a scaled Catalan number.
    B = 360000
    A = B - 357**2
    require(0 < A-16*10000 < A < B, 'series range')
    def bj(j):
        return F(comb(2*j,j), (2*j-1)*4**j)

    loss = F(0)
    for j in range(1,37):
        numerator = sum(comb(j,k)*A**(j-k)*(-10000)**k*comb(2*k,k)**2 for k in range(j+1))
        loss += bj(j)*F(numerator, B**j)
    loss += bj(37)*F(A**37, B**36*(B-A))
    cap = 2+F(357**2,80000)-6*(1-loss)
    require(cap < F(-465875, M), 'half filling')
    print('PASS half filling, upper in millionths', -(-M*cap//1), flush=True)


def response(n):
    if n == 256:
        # The old tail uses the polygon. Only first harmonics in either variable.
        return [F(1), F(4*n*n, 4*n*n-5)]
    require(n == 128 and 4*(122-1)//2 + 6 < 2*n, 'kernel band')
    # Coefficients of (1+x+...+x^121)^4 by inclusion-exclusion.
    def b(j):
        t = 242+j
        return sum((-1)**k * comb(4,k)*comb(t-122*k+3,3) for k in range(t//122+1))
    require(all(b(i) > 0 for i in range(7)), 'kernel factors')
    return [F(b(0), b(i)) for i in range(7)]


def fourier(mode, mu, row):
    # Signed Laurent monomials. Each product cos(i*k1)cos(j*k2)
    # contributes equally to the four signed frequency choices.
    s, _, _, _, _, _, _, *weights = row
    p, e, t, v = {}, {}, {}, {}
    def put(target, i, j, value):
        for u in (i,-i):
            for w in (j,-j):
                target[u,w] = target.get((u,w),0) + F(value,4)
    for poly, sign in [(e,1), (t,mode)]:
        put(poly,1,0,-2)
        put(poly,0,1,-2*sign)
        put(poly,1,1,F(4*sign,5))
    put(v,1,0,s)
    if mode == 1:
        put(v,0,1,-s)
        harmonics = [(1,0),(2,0),(2,1),(3,0),(3,1),(3,2),(4,0),(4,1),(5,0)]
    else:
        harmonics = [(i,0) for i in range(6)] + [(i,2) for i in range(4)] + [(0,4),(1,4)]
    if mu is not None:
        require(len(weights) == len(harmonics), 'basis length')
        for (i,j), coeff in zip(harmonics,weights):
            put(p,i,j,coeff)
            if mode == 1:
                put(p,j,i,-coeff)
        for (i,j), coeff in p.items():
            for part in (e, t, {(0,0):-2*mu}):
                for (u,w), value in part.items():
                    v[i+u,j+w] = v.get((i+u,j+w),0) + coeff*value
    return e, t, v, {k:8*c for k,c in p.items()}


def sample(poly, n, trig, factors):
    # Direct use of cos((i*x+j*y)pi/n). Each nonzero signed conjugate
    # pair occurs once in terms. All accepted arithmetic uses integers.
    terms = []
    norm = F(0)
    for (i,j), z in poly.items():
        require(poly[-i,j] == z == poly[i,-j], 'evenness')
        if (i,j) < (0,0):
            continue
        c = z * factors[abs(i)] * factors[abs(j)] * (2 if i or j else 1)
        norm += abs(c)
        if c:
            terms.append((i,j,(Q*c+F(1,2))//1))
    require(norm <= 200 and len(terms) <= 169, 'Laurent error')
    if not terms:
        return [0]*((n+1)**2)
    result = []
    period = 2*n
    # Sample with one dot product per node, then round to the nearest unit 1/U.
    divisor = Q*Q//U
    for x in range(n+1):
        vals = [divisor//2]*(n+1)
        for i,j,c in terms:
            phase = i*x
            vals = [v+c*trig[(phase+j*y)%period] for y,v in enumerate(vals)]
        result.extend(v//divisor for v in vals)
    return result


def positive(a,b,c,d,e,f,g,h,i,j):
    # Direct expansion of 4x4 leading principal determinants. Last
    # determinant is j*det3 minus the adjugate form of (d,g,i).
    det2 = a*e-b*b
    det3 = a*e*h + 2*b*c*f - a*f*f - e*c*c - h*b*b
    adj = d*d*(e*h-f*f) + g*g*(a*h-c*c) + i*i*det2
    adj += 2*(d*g*(c*f-b*h) + d*i*(b*f-c*e) + g*i*(b*c-a*f))
    return a > 0 and det2 > 0 and det3 > 0 and j*det3 > adj

def endpoint(stream, mode, mu_int, params, trig, threshold):
    if mu_int is None:
        n = 256
        mu = None
        offset = 0
        energy = F(-9275,10000)
    else:
        n = 128
        mu = F(mu_int,M)
        offset = 64
        energy = min(F(-798620,M)+mu/8, F(-662600,M), F(-465875,M)-mu/8)
    require(all(type(a) is int for a in params), 'integer parameters')
    row = [F(x,M) for x in params]
    s,m,b,a,c,g = row[:6]
    require(s>0, 'positive multiplier')
    matrices = [sample(poly, n, trig[n], response(n)) for poly in fourier(mode,mu,row)]
    # Per scalar, cosine error <= 1/Q and coefficient rounding <= 1/(2Q)
    # per term. Final rounding costs 1/2 unit. A matrix entry uses at most
    # three scalars and each row has four entries, so reserve seven units.
    require(12*(F((200+169)*U,Q)+F(1,2)) < 7, 'entry enclosure')
    m0,b0,a0,c0,g0 = [100*z for z in params[1:6]]
    count = (n+1)**2
    records = stream.read(80*count)
    require(len(records)==80*count, 'stream size')
    sums = [0]*10
    mass = 0
    for index, raw in enumerate(iter_unpack('<10q',records)):
        x,y = divmod(index,n+1)
        multiplicity = (1+(x!=0 and x!=n))*(1+(y!=0 and y!=n))
        mass += multiplicity
        z = list(raw)
        for i in (0,4,7,9):
            z[i] += offset
        require(positive(*z), 'Y')
        # Trace terms are formed only after computing all ten integrals.
        for i,val in enumerate(z):
            sums[i] += multiplicity*val
        eps,tilde,v,w = [part[index] for part in matrices]
        require(positive(z[0]+eps-m0-7, z[1]+eps+b0, z[2]+v+a0, z[3]+v+w+c0,
                         z[4]+eps+4*U-m0-7, z[5]+v+w+c0, z[6]+v+2*w+g0,
                         z[7]-tilde+m0-7, z[8]-tilde-b0, z[9]-tilde-4*U+m0-7),
                'Y+K-7I')
    require(mass == (2*n)**2, 'weights')
    integrated = [F(w,U*mass) for w in sums]
    value = energy - F(7,4) + m/8
    for i,p in [(0,9),(4,7),(7,9),(9,7)]:
        value += F(p,16)*integrated[i]
    # Exact maximum over 2 Re d in [-1,1].
    diff = integrated[3]-integrated[5]-c
    maximum = max(value+diff,value-diff)
    require(maximum > 0 and (M*maximum)**2 < 2*(s*threshold)**2, 'strict final comparison')
    return 1+isqrt((M**2*maximum**2/(2*s**2))//1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('witness',type=Path)
    parser.add_argument('--tables',type=Path,default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    data = tables(args.tables)
    half_energy()
    trig = {n: angles(n) for n in (128,256)}
    cut1,cut2 = 8*(798620-662600),8*(662600-465875)
    require((cut1,cut2)==(1088160,1573800), 'energy kinks')
    require(-798620-1500000//8 <= -927500 and -465875-3700000//8 <= -927500, 'tail energy')
    edges = [-1500000,-350000,60000,310000,430000,550000,650000,750000,850000,
             935000,1025000,cut1,1150000,1400000,cut2,1900000,2400000,3000000,3700000]
    names = 'AX0 AX1 AX2 AX3 MID0 AX4 MID1 AX5 MID2 AX6 AX7 AX7 AX8 AX9 AX9 AX10 AX11 AX12'.split()
    count = 0
    with gzip.open(args.witness,'rb') as stream:
        for mode, threshold, key in [(1,378200,2),(-1,161730,5)]:
            best = endpoint(stream,mode,None,data['ROWS'][key][1:],trig,threshold)
            count += 257**2
            worst = 'tails'
            if mode == 1:
                grid = [edges[0],cut1,cut2,edges[-1]]
                rows = ['UNIFORM']*3
            else:
                grid,rows = edges,names
            require(len(grid)==len(rows)+1 and all(l<r for l,r in zip(grid,grid[1:])), 'segments')
            require(cut1 in grid and cut2 in grid, 'affine pieces')
            done = set()
            for left,right,name in zip(grid,grid[1:],rows):
                for mu in (left,right):
                    if (name,mu) in done:
                        continue
                    val = endpoint(stream,mode,mu,data[name],trig,threshold)
                    if val > best:
                        best,worst = val,mu
                    done.add((name,mu))
                    count += 129**2
            print('PASS',('00' if mode==1 else '0pi'),'upper in millionths',best,
                  'at mu in millionths',worst,'interior tests',len(done),flush=True)
        require(not stream.read(1) and count==764456, 'certificate length')
    print('PASS',count,'pairs of positive matrices, independent integer replay')


if __name__=='__main__':
    main()
