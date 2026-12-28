"""Exact-integer residuals and variation bounds for PC-91006. Python 3.10+."""
from math import comb, isqrt
from fractions import Fraction as Q

A, B, C, D, E, F = 238080, 100, 86840, 745, 62180, 16180
L = 100000
COUNT, YEND = 1200, 500
GRID, SCALE, ORDER = 1 << 18, 10 ** 24, 30

# Polynomials P=(1+y^2)N, N=(1+dy^2)(1+fy^2), M=NV with common scale L^3.
nn = [L**3, 0, (D+F)*L**2, 0, D*F*L]
pp = [x+y for x, y in zip(nn+[0, 0], [0, 0]+nn)]
mm = [0, (A-C-E)*L**2, 0, (A*(D+F)+B*L-C*F-E*D)*L,
      0, A*D*F+B*(D+F)*L, 0, B*D*F]
assert min(pp+mm+nn) >= 0 and A > E+C > 0
bases = [[[(comb(j,i)*v*GRID**(7-j), j-i)
           for j,v in enumerate(poly) if v and j >= i]
          for i in range(8)] for poly in (nn, pp, mm)]

def shift(base, yp, hp):
    return [hp[i]*sum(c*yp[j] for c,j in terms) for i,terms in enumerate(base)]

def step(n, y, h, r):
    yp = [y**i for i in range(8)]
    hp = [h**i for i in range(8)]
    # P_j = grid^8 * coefficient of P, X and Z include 2h/grid.
    p = [GRID*t for t in shift(bases[1], yp, hp)]
    x = [2*n*h*t for t in shift(bases[0], yp, hp)]
    z = [2*h*t for t in shift(bases[2], yp, hp)]
    # Multiplying -2(n,0,V) cross r gives (2V r_y,2n r_z-2V r_x,-2n r_y).
    u,v,w = [[0]*7+[s] for s in r]
    penalty = 0
    for k in range(ORDER+8):
        m = k+7
        a = sum(z[j]*v[m-j] for j in range(8))
        b = sum(x[j]*w[m-j]-z[j]*u[m-j] for j in range(8))
        c = -sum(x[j]*v[m-j] for j in range(5))
        for j in range(1, 7):
            t = p[j]*(k+1-j)
            i = m+1-j
            a -= t*u[i]
            b -= t*v[i]
            c -= t*w[i]
        den = p[0]*(k+1)
        if k < ORDER:
            u.append(a//den)
            v.append(b//den)
            w.append(c//den)
            penalty += 3
        else:
            penalty += (abs(a)+abs(b)+abs(c)+den-1)//den
            u.append(0)
            v.append(0)
            w.append(0)
    return (sum(u),sum(v),sum(w)), penalty

def sample(n):
    r=(0,0,SCALE)
    steps=err=y=0
    while y < YEND*GRID:
        t=y/GRID
        V=t*(A+B*t*t-C/(1+D*t*t/L)-E/(1+F*t*t/L))/L
        h=min(YEND*GRID-y,max(1,int(GRID*min(.09*(1+t),1.75*(1+t*t)/(V+n)))))
        assert 0 < h <= YEND*GRID-y
        r, cost=step(n, y, h, r)
        y += h
        steps += 1
        err += cost
    z=sum(t*YEND**j for j,t in enumerate(mm))
    x=n*sum(t*YEND**j for j,t in enumerate(nn))
    projection=Q(abs(r[0]*x+r[2]*z),SCALE*isqrt(x*x+z*z))
    # q <= n(1+y^2)(a+3by^2+c+e)/(2b^3 y^9) at the cutoff.
    cutoff=Q(n*(1+YEND**2)*(A+3*B*YEND**2+C+E)*L**2,B**3*YEND**9)
    upper=projection+Q(err,SCALE)+cutoff
    return (upper.numerator*10**10//upper.denominator+1)**2, steps, err

def finite():
    total=steps=error=0
    for n in range(1, COUNT+1):
        val, count, cost=sample(n)
        total+=val
        steps+=count
        error=max(error,cost)
        if n in (1,10,100,300,500,COUNT):
            print(f"n <= {n}, sum upper in units 1e-20 = {total}, steps = {steps},"
                  f" worst residual bound in units 1e-24 = {error}",flush=True)
    return Q(total,10**20)

# Integer polynomials in (u,lambda).
class P(dict):
    def __add__(p,q):
        if isinstance(q,int):
            q=P({(0,0):q})
        out=P(p)
        for key,b in q.items():
            t=out.get(key,0)+b
            if t: out[key]=t
            else: out.pop(key,None)
        return out
    __radd__=__add__
    def __mul__(p,q):
        if isinstance(q,int): return P((k,a*q) for k,a in p.items() if a*q)
        out=P()
        for (i,j),a in p.items():
            for (k,l),b in q.items():
                key=i+k,j+l
                out[key]=out.get(key,0)+a*b
        return P((k,a) for k,a in out.items() if a)
    __rmul__=__mul__
    def __sub__(p,q): return p+(-1)*q
    def __pow__(p,r):
        if r==0:return P({(0,0):1})
        if r%2:return p*p**(r-1)
        t=p**(r//2)
        return t*t
    def diff(p):
        return P(((i-1,j),i*a) for (i,j),a in p.items() if i)
    def sub(p,axis,lo,hi,den):
        # x=(lo+hi*t)/(den*(1+t)), or (lo+t)/den for hi=None
        r=max(k[axis] for k in p)
        out=P()
        for m in set(k[axis] for k in p):
            coeff=[0]*(r+1)
            for i in range(m+1):
                v=comb(m,i)*lo**(m-i)*hi**i*den**(r-m) if hi is not None else comb(m,i)*lo**(m-i)*den**(r-m)
                if v:
                    for j in range(r-m+1) if hi is not None else [0]:
                        coeff[i+j]+=v*comb(r-m,j)
            for k,a in p.items():
                if k[axis]==m:
                    for j,c in enumerate(coeff):
                        if c:
                            key=(j,k[1]) if axis==0 else (k[0],j)
                            out[key]=out.get(key,0)+a*c
        return P((k,a) for k,a in out.items() if a)
    def signs(p):
        s=""
        for i in sorted(set(k[0] for k in p)):
            row=[a for k,a in p.items() if k[0]==i]
            s+= "+" if min(row)>0 else "-" if max(row)<0 else "?"
        return s

u=P({(1,0):1})
t=P({(0,1):1})
rn=u*u+t
na=L*t+D*u*u
nb=L*t+F*u*u
nv=B*na*nb
mv=u*((A*t+B*u*u)*na*nb-L*t*t*(C*nb+E*na))
den=nv*nv+mv*mv
fv=rn*nv*(mv.diff()*nv-mv*nv.diff())
df=2*fv.diff()*den-3*fv*den.diff()
jv=rn*nv*df
dj=jv.diff()*den-3*jv*den.diff()
kv=rn*nv*dj
dk=2*kv.diff()*den-9*kv*den.diff()
def tail():
    # Exact endpoint checks for lambda and sigma^2.
    assert COUNT==1200 and B*1000==L and YEND==500
    assert 11000**3 <= (1000*COUNT)**2
    assert 20000**3 >= (1000*2800)**2
    assert 500**3*1000**2 <= 64*COUNT**4

    for name,poly,target in [
        ("df",df,"+"*12+"-"*3),
        ("dj",dj,"+"*19+"-"*3+"+"*3),
        ("dk",dk,"+"*25+"-"*3+"+"*3+"-"*3),
        ("k",kv,"+"*22+"-"*3+"+"*3)]:
        signs=poly.sub(1,0,1,11000).signs()
        assert signs==target
        print(f"{name} signs by ascending u powers: {signs}")

    def positive(poly,region='all',band=False):
        z=poly.sub(1,11,20,220000) if band else poly.sub(1,0,1,11000)
        edges=[0,5,7,8,9,10,11,12,14,16,20,None]
        for lo,hi in zip(edges,edges[1:]):
            if (region=="left" and lo>=10) or (region=="right" and lo<10):
                continue
            assert min(z.sub(0,lo,hi,10).values())>=0, (lo,hi,region)

    positive(4*den**3-fv*fv)
    positive(16*den**6-jv*jv)
    positive(256*den**9-kv*kv)
    positive(121*den**9-kv*kv,band=True)
    for side,factor in (("left",nv),("right",mv)):
        positive(9*den**4*factor-2*kv,side)
        positive(3*den**4*factor-kv,side,True)
    print("Size bounds by coefficient positivity: passed")
    eps=Q(1,500)
    extra=256*eps+3*eps*(80+384*eps)+(8+24*eps)*6*eps**2*(8+48*eps)
    assert extra<1
    rest=Q(10**6,3*64)*(Q(18**2,COUNT**3)+Q(26**2-18**2,2800**3))
    print("Tail upper =",rest)
    return rest

if __name__=="__main__":
    assert __debug__
    rest=tail()
    first=finite()
    upper=Q(1,2)+first+rest
    print("Total upper =",upper)
    assert upper<Q(5048,10000)
    print("PASS: asymptotic coefficient < 0.5048")
