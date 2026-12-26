"""Check every H20 grid using a second implementation of the inequalities.

Only the targets, coefficient choices and margins are taken from the first
verifier's text output. The checks use audit_transform's independent full
energy classes and direct Bernstein assembly. The transform below uses
an even cosine matrix with a separate scale and 20 geometric terms.
Run with Python 3.10+ and NumPy, for example python -I -B audit_all.py.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from audit_transform import (check, cosines, witness, scalar_checks,
                             REPORT, T, SHIFT, A, D, ceil, bounded)

C = 1 << 26
P = 1 << 25
ERR = 6
M = 20


def second_bounds(B, high_cos, ids, nodes):
    # The signed truncation from the degree-20 cosine polynomial at scale
    # D has error < 2/D. Round to nearest at scale C. Error <= 5/(8*C).
    trig = (high_cos+8)//16
    check(D == C*16 and bounded(trig,C), 'cosine units')
    n = B//2+1
    j = np.arange(n, dtype=np.int64)
    w = trig[(j[:,None]*j[None,:]) % B].copy()
    w[:,1:-1] *= 2
    check(4*B*P*C < 2**63 and 32*M*P**2 < 2**63, 'range')
    # Input rounding costs <1. Two normalized passes each cost
    # 3*5/8 + 1/2 using the exact transform of the rounded input for
    # comparison, since both cosine scales use row norms <= 1.
    check(1+2*(Q(15,8)+Q(1,2)) <= ERR < P, 'error budget')

    def transform(a):
        check(bounded(a,3*P), 'input')
        for _ in range(2):
            a = (w @ a.T + B*C//2)//(B*C)
            check(bounded(a,3*P), 'pass')
        return a

    # Work on energy classes constructed by enumerating the unfurled grid.
    # Symmetry in each axis suffices. Both orders of the axes are evaluated.
    data = np.empty((M,3,len(nodes)),dtype=np.int64)
    for i,(_,_,q,h,_) in enumerate(nodes):
        num, den = 2*A*P, q+A
        for m in range(M):
            x,y = num,den
            for power in range(3):
                check(abs(x)<=3*P*y,'input amplitude')
                data[m,power,i] = x//y
                x *= h+SHIFT
                y *= T
            num *= q-A
            den *= q+A

    scores = np.zeros((n,n),dtype=np.int64)
    radii = np.zeros_like(scores)
    for row in data:
        u,v,z = [transform(a[ids[:n,:n]]) for a in row]
        scores += u*z+v*v
        radii += ERR*(abs(u)+abs(z)+2*abs(v)+2*ERR)
    den = 8*P*P
    tail = ceil(den*9*Q(11,20)**(2*M))
    low = high = mass = delta = variance = 0
    for i,(vals,errs) in enumerate(zip(scores.tolist(),radii.tolist())):
        for j,(y,e) in enumerate(zip(vals,errs)):
            v,r = 5*y,5*e+tail
            if i==j==0:
                low,high = v-r,v+r
            else:
                weight = (1 if i in (0,n-1) else 2)*(1 if j in (0,n-1) else 2)
                delta = max(delta,r-v)
                mass += weight*max(0,r-v)
                variance += weight*(abs(v)+r)**2
    return Q(low,den),Q(high,den),Q(delta,den),Q(mass,den),Q(variance,den*den)


def run(row):
    L,target,f,claimed = row
    B = 384 if L==768 else L
    c,high_cos = cosines(B)
    ids,nodes = witness(c)
    lo,hi,delta,mass,sq = second_bounds(B,high_cos,ids,nodes)
    kt,kl,ku,controls = scalar_checks(nodes,B,L,target,Q(f,T))
    d = kl-hi-delta
    check(d>0 and ku>=lo, ('denominator',L))
    coef = d**3/(d*d+sq+2*delta*(ku-lo+mass))
    check(coef>=Q(f,T)>0, ('coefficient',L,coef,f))
    margin = min(controls)*REPORT//1
    check(margin>=claimed>0, ('Bernstein',L,margin,claimed))
    return L,target,coef*REPORT//1,margin


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=4)
    jobs = parser.parse_args().jobs
    check(1<=jobs<=16,'worker count')
    rows = [tuple(map(int,l.split())) for l in
            (HERE/'check_spectral.txt').read_text('ascii').splitlines()
            if l and l[0].isdigit()]
    rows.append((768,510,180996,267603817829))
    check([r[0] for r in rows]==list(range(20,769,4)), 'complete range')
    check([r[1] for r in rows]==[370,440,470,485,494,501,505,508]+[510]*180,
          'target claims')
    print('L_min   Umax/0.001   independent_F_floor/1e-15   independent_margin_floor/1e-15')
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for result in pool.map(run,rows):
            print(*result,flush=True)
    print('PASS all 187 direct grids and the reference grid for L >= 768.')


if __name__=='__main__':
    main()
