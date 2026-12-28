"""Independent polynomial identities for the stationarity certificate.
Seven distinct rational cosine values per coordinate determine degrees <= 6.
This also exercises the axial constant and the uniform exchange signs.
"""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify_station as st

def need(ok):
    if not ok:raise ArithmeticError('polynomial audit failed')

def cheb(x):
    a=[F(1),x]
    while len(a)<7:a.append(2*x*a[-1]-a[-2])
    return a

def test():
    b,_,_=st.prepare()
    need((st.N,st.D,st.G)==(128,6,10**6))
    m=122
    # The Fourier coefficients are also the middle coefficients of
    # (1+z+...+z^(m-1))^4, by bounded compositions of four integers.
    def coeff(n):
        return sum((-1)**j*comb(4,j)*comb(n-m*j+3,3)
                   for j in range(5) if n>=m*j)
    need(b==[coeff(2*m-2+i) for i in range(7)])
    grid=[cheb(F(j,3)) for j in range(-3,4)]
    seen=set()
    for mode,_,plans in st.PLANS:
        for lo,hi,row in plans:
            for mu_int in (lo,hi):
                if (mode,mu_int,row) in seen:continue
                seen.add((mode,mu_int,row))
                mu=F(mu_int,10**6)
                polys=st.fields(mode,mu,row)
                need(all(0<=i<=6 and 0<=j<=6 for p in polys for i,j in p))
                s=F(row[0],10**6)
                for a,b in product(grid,repeat=2):
                    x,y=a[1],b[1]
                    if mode==1:
                        basis=[x-y,a[2]-b[2],a[2]*y-x*b[2],a[3]-b[3],
                               a[3]*y-x*b[3],a[3]*b[2]-a[2]*b[3],
                               a[4]-b[4],a[4]*y-x*b[4],a[5]-b[5]]
                        form=x-y
                    else:
                        basis=a[:6]+[v*b[2] for v in a[:4]]+[b[4],x*b[4]]
                        form=x
                    need(len(row)==7+len(basis))
                    g=sum(z*r for z,r in zip(basis,row[7:]))/10**6
                    e=-2*x-2*y+4*x*y/5
                    t=e if mode==1 else -4*x-e
                    v=s*form+g*(e+t-2*mu)
                    expected=(e,t,v,8*g)
                    for p,w in zip(polys,expected):
                        need(sum(a[i]*b[j]*c for (i,j),c in p.items())==w)
    need(len(seen)==38)
    print('PASS 7 kernel coefficients and',len(seen)*49*4,'exact rational evaluations')

if __name__=='__main__':test()
