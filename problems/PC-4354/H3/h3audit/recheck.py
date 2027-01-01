"""Independent rational audit. Python standard library, no imports from the original checkers."""
from fractions import Fraction as Q
import hashlib
import json
import sys
from pathlib import Path

R = Q(7, 8)
POINTS = {R: Q(-731892, 10**6), Q(1): Q(-480223122, 10**9),
          Q(3, 4): Q(-868677209, 10**9)}
LOWER = Q(-162613, 200000)
SLOPE = Q(1041466727786596844, 576460752303423488)
A = Q(218818897, 10**9)
B = Q(22371, 100000)
P = Q(103, 200)

def check(condition, message):
    if not condition:
        raise ValueError(message)

def tables(src, digest):
    raw = Path(src).read_bytes()
    check(hashlib.sha256(raw).hexdigest() == digest, 'wrong input table')
    obj = json.loads(raw)
    check(obj['U'] == 8, 'interaction')
    items = []
    for family in obj['families']:
        for a, b, lam, poly in family:
            check(Q(a) < Q(b) and Q(lam) > 0 and len(poly) == 3, 'invalid row')
            items.append((Q(a), Q(b), Q(lam), [tuple(map(Q, u)) for u in poly]))
    return items

def row_value(row, field, density, trial):
    # Full scalar inequality evaluated at a single point, including density.
    a, b, lam, points = row
    r, s, t = (h + k*(density - R) for h, k in points)
    x = (field - a)/(b-a)
    cost = r + x*(2*(s-r) + x*(t-2*s+r))
    return (POINTS[trial] + field*(density-trial) - cost)/lam

def make_lines(rows, left, right):
    # Each active row supplies three affine functions of absolute density.
    # Recover the functions by collocation on the field x density rectangle.
    middle = (left + right)/2
    t = min(POINTS, key=lambda trial: POINTS[trial]-trial*middle)
    out = []
    for row in rows:
        if left < row[0] or right > row[1]:
            continue
        cols = []
        for n in (0, 1):
            l, m, r = (row_value(row, x, n, t) for x in (left, middle, right))
            cols.append((l, 2*m-(l+r)/2, r))
        out.append(tuple((p, q-p) for p, q in zip(*cols)))
    check(out, (left,right,'uncovered field range'))
    return out

def affine(lines, density):
    return max(Q(0), *(h + k*density for h,k in lines))

def fixed(rows, lower, upper, width, high):
    # Check inclusion in the *larger* rectangle [.25, high] from just
    # two trials. Endpoint tests suffice because both tests are affine.
    low = Q(1, 4)
    for n in (lower, upper):
        e = LOWER + SLOPE*(n-R)
        check(e + low*(Q(3,4)-n) >= POINTS[Q(3,4)], 'left fixed field')
        check(e + high*(1-n) >= POINTS[1], 'right fixed field')
    cuts = sorted({low, high} | {x for row in rows for x in row[:2] if low < x < high})
    stack = [(x,y,0) for x,y in zip(cuts, cuts[1:])]
    max_depth = 0
    boxes = 0
    worst = Q(0)
    while stack:
        l,h,depth = stack.pop()
        max_depth = max(depth,max_depth)
        choice = min(max(affine(lines, lower), affine(lines, upper))
                     for lines in make_lines(rows,l,h))
        if 8*choice**2 < width**2:
            boxes += 1
            worst = max(worst,8*choice**2)
        else:
            check(depth < 44, ('fixed unresolved', l,h))
            m = (l+h)/2
            stack.extend([(l,m,depth+1),(m,h,depth+1)])
    gap = (width**2 - worst)*10**20
    check(gap>=1,'fixed slack')
    print('density', lower, upper, 'bound',width,'boxes',boxes,'depth',max_depth,
          'squared slack >=',gap.numerator//gap.denominator,'x 1e-20')

def joint(rows, path, target, penalty):
    cert = [tuple(map(Q,z)) for z in json.loads(Path(path).read_bytes())]
    check(len(cert)>0,'empty witness')
    # Endpoint fields forced by the 3/4 and half-filled trials.
    start = (LOWER-POINTS[Q(3,4)])/(R-Q(3,4))
    end = (POINTS[1]-LOWER)/(1-R)
    check(cert[0][0] == start and cert[-1][1] == end and end < 4, 'field window')
    boxes = 0
    max_depth = 0
    worst = Q(100)
    prev = start
    for left, right, slope in cert:
        check(prev == left and left < right, 'coverage')
        prev = right
        pool = make_lines(rows, left, right)
        # On every density cell find ONE usable row. The maximum over
        # its clipped Bernstein coefficients is convex in density.
        def values(n):
            return tuple(affine(row,n) for row in pool)
        stack = [(Q(0),Q(1),values(0),values(1),0)]
        while stack:
            n,m,L,M,depth = stack.pop()
            max_depth = max(depth,max_depth)
            x,y = n-R,m-R
            e = target**2+slope*x+penalty*x*x
            f = target**2+slope*y+penalty*y*y
            g = target**2+slope*(x+y)/2+penalty*x*y
            # Three coefficients of the slack from squaring a chord.
            margin = max(min(e-8*i*i,f-8*j*j,g-8*i*j) for i,j in zip(L,M))
            if margin>0:
                worst = min(worst,margin)
                boxes += 1
            else:
                check(depth < 48, ('joint unresolved',left,right,n,m))
                c = (n+m)/2
                Z = values(c)
                stack.extend([(n,c,L,Z,depth+1),(c,m,Z,M,depth+1)])
    check(worst*10**20>=1,'collective slack')
    print(Path(path).name,'fields',len(cert),'rectangles',boxes,'depth',max_depth,
          'squared slack >=',int(worst*10**20),'x 1e-20')

def main(new, old, witnesses):
    nw = tables(new,'8ab2cbb2e6c0280c51532e68d5f240b93cc594602b7d9c6918bc42845a912f47')
    prior = tables(old,'e6937ed43b8b23b288102cc2b6ee3c73c8918b0b8fd2b0c6bbbc48b6a505910d')
    high = Q(63,20)
    check(len(nw)==7 and len(prior)==15 and prior[4][:2]==(Q(9,4),high),'field data')
    fixed(nw, R,R,A,Q(27,10))
    for base, ceiling in [('0.86','0.23'),('0.8733','0.22'),('0.875',A),
            ('0.88','0.21553'),('0.89','0.21237'),('0.90','0.21038'),('0.91','0.20938')]:
        fixed(nw+[prior[4]],Q(base),Q(23,25),Q(ceiling),high)
    joint(nw+prior,Path(witnesses)/'witness.json',B,Q(0))
    joint(nw+prior,Path(witnesses)/'trades.json',A,P)
    v=(Q(11,50)**2-A**2)/P
    check(v > Q('0.00100638') > Q('0.06344')**2/4,'support width')
    print('required variance above',v, 'for amplitude at least 0.22')
    print('passed')

if __name__=='__main__':
    if len(sys.argv)==4:
        main(*sys.argv[1:])
    elif len(sys.argv)==1:
        root=Path(__file__).resolve().parents[1]
        main(root/'h3/H03-pair-order-ceiling/lines.json',
             root.parents[1]/'h3/wang/source/lines.json',root/'h3next')
    else:
        raise SystemExit('recheck.py FILE_7079 FILE_5902 WITNESS_DIRECTORY')
