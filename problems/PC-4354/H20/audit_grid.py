"""Optional audit of the finite sums, using every original momentum pair.

Run with Python 3.10+ from this directory. This checks the counting shortcut
and samples the rational tables. The analytic estimates are in README.md.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial
import runpy
if not __debug__:
    raise RuntimeError('The audit requires Python assertions.')
v = runpy.run_path(str(Path(__file__).with_name('verify.py')))

W,D,S = [v[x] for x in ('W','D','S')]
sizes = list(range(16,1024,4))+[2048]
n=0
for L in sizes:
    low,u,d = max(row for row in v['RANGES'] if row[0]<=L)
    if L<=128:
        x=v['Params'](L,u,d)
        tab=v['SmallTable'](x.entry) if L<128 else [x.entry(j) for j in range(4*D+1)]
        vv = Q(7,16) if L==128 else Q(7*L*L-8,16*L*L)
        g=vv*(1-vv)
        cc=g-Q(d,2000)
        ss=Q(14 if L<28 else 20,1000)
        for j in range(0,4*D+1,131 if L==128 else 1933):
            z=Q(1,2)-vv+Q(j*1000,D*u)
            vals=((z-ss)**2/(z*z+cc),(z-ss)/(z*z+cc),z**4/(z*z+g)**2)
            assert tuple(Q(int(a*S),S) for a in vals)==v['unpack'](tab[j],S)
        assert 0 < cc and x.g==g and x.s==ss
    c = v['cosine_lowers'](L)
    if L<=128 or L in (512,1020,2048):
        for j in range(0,L//2+1):
            t=Q(355*j,113*L)
            assert max(0,int(W*sum((-t*t)**k/factorial(2*k) for k in range(10))))==c[j]
    a=c+c[-2:0:-1]
    assert len(a)==L
    # Sum over the original momentum labels using unsigned cosines modulo L.
    # In particular, no same-parity slicing, triangle or multiplicity corrections.
    assert W*W==4*D*(1<<25)
    direct = sum(sum(tab[(a[(i+j)%L]*a[i-j])>>25] for j in range(L))
                 for i in range(L))
    assert v['unpack'](direct,S*L*L)==v['full_sums'](L,tab),L
    n+=L*L
    if L%256==0:
        print('Checked through',L,flush=True)
print('PASS',len(sizes),'grids,',n,'momenta',flush=True)
