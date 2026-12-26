"""Exact certificate for PC-4354 H20. Python 3.10+, standard library only.
Read README.md for the operator argument and the all-size error bound.
All inequalities use integer or rational arithmetic. No downloaded inputs.
"""
from fractions import Fraction as Q
from math import factorial, lcm

# First allowed side length, U_0 in thousandths, d in thousandths.
RANGES = [(16,235,185), (20,335,170), (24,383,165), (28,418,185),
          (32,433,185), (36,442,185), (40,448,185), (44,452,185),
          (48,454,185), (56,457,185), (64,459,185), (80,460,185),
          (128,460,185)]
TAIL = 1024
REF = 2048
W = 1 << 22      # cosine scale
D = 1 << 17      # absolute energy scale
S = 10**12       # scalar function scale
BASE = 10**24    # pack three nonnegative sums without carries

def require(ok, why):
    if not ok:
        raise ArithmeticError(why)

def atan_inv(n, count):
    return sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(count))

def pi_check():
    # Odd and even lengths give alternating upper and lower bounds.
    top = 16*atan_inv(5,11)-4*atan_inv(239,4)
    bottom = 16*atan_inv(5,10)-4*atan_inv(239,5)
    require(bottom < top < Q(355,113) < Q(22,7), 'pi')
    require((Q(355,113)-bottom)/2 + Q(8,5)**20/factorial(20) < Q(1,W),
            'cosine error')

def cosine_lowers(L):
    # cos(pi*j/L), j=0..L/2. Replace pi by 355/113, use through degree 18.
    q = 113*L
    q2 = q*q
    r = [factorial(18)//factorial(2*i) * q2**(9-i) for i in range(10)]
    values = []
    for j in range(L//2+1):
        a = -(355*j)**2
        b = r[-1]
        for k in range(8,-1,-1):
            b = a*b+r[k]
        values.append(max(0,(b*W)//r[0]))
    require(values[0] == W and values[-1] == 0,'cos endpoints')
    return values


class Params:
    def __init__(self,L,u,d):
        self.v = Q(7,16) - (Q(1,2*L**2) if L<128 else 0)
        lo = Q(7,16)-Q(1,min(L,128)**2)
        self.gl = lo*(1-lo)
        self.g = self.v*(1-self.v)
        self.u = Q(u,1000)
        self.d = Q(d,1000)
        self.s = Q(20 if L>=28 else 14,1000)
        self.c = self.g-self.d/2
        require(0 < 2*self.s < Q(1,16) and self.c > Q(153,1000),'parameters')
        self.eta = Q(1,S)+(Q(16,W)+Q(1,D))/(self.u*self.c)
        # z=(a+b*j)/q, where j/D is the rounded energy
        intercept = Q(1,2)-self.v
        step = Q(1,D)/self.u
        q = lcm(intercept.denominator,step.denominator,self.s.denominator,
                self.g.denominator,self.c.denominator)
        a,b,t = [int(q*x) for x in (intercept,step,self.s)]
        c,g = [int(q*q*x) for x in (self.c,self.g)]
        def entry(j):
            z = a+b*j
            zz = z*z
            r = S*(z-t)**2//(zz+c)
            h = S*(z-t)*q//(zz+c)
            p = S*zz**2//(zz+g)**2
            require(0<=r<=S and 0<=h<=2*S and 0<=p<=S,'packing')
            return (p*BASE+h)*BASE+r
        self.entry = entry

class SmallTable(dict):
    def __init__(self,bound):
        super().__init__()
        self.bound=bound
    def __missing__(self,j):
        x=self.bound(j)
        self[j]=x
        return x


def full_sums(L, values):
    # (i+j,i-j) mod L has two preimages iff the coordinates have the same
    # parity. Fold both cosine factors into the first quadrant, then use
    # symmetry under coordinate exchange. Integer weights in the two orbits
    # are 2 for the endpoint indices and 4 for each interior index.
    c = cosine_lowers(L)
    last=L//2
    total=0
    for i,x in enumerate(c):
        wi=2 if i in (0,last) else 4
        col = [values[(4*x*c[j]*D)//(W*W)] for j in range(i%2,i,2)]
        total += wi*wi*values[(4*x*x*D)//(W*W)] + 8*wi*sum(col)
        if i and not i%2:
            total -= 4*wi*col[0]  # first off-diagonal entry has multiplicity two
    require(4*L*L*S < BASE,'no carries')
    return unpack(total,2*L*L*S)

def unpack(x,den):
    y,r = divmod(x,BASE)
    p,h = divmod(y,BASE)
    return Q(r,den),Q(h,den),Q(p,den)


def bounds(L,x,table,tail=False):
    # Return lower R, lower and upper m, lower P, and support fraction upper bound.
    r,h,p = full_sums(REF if tail else L,table)
    r0,h0,p0 = unpack(table[0],S)
    if tail:
        require(L==TAIL and x.u==Q(460,1000) and x.c==Q(63,256)-Q(185,2000),
                'uniform tail')
        err = Q(1,REF**2)+Q(1,L**2)
        return ((r-105*err)/2, (h-x.eta-550*err)/2,
                (h+x.eta+550*err)/2+(h0+Q(1,S))/L,
                (p-160*err)/2, Q(1,2)+Q(1,L))
    a = Q(2*L-2,L*L)
    m = (h+a*h0)/2
    return ((r+a*r0)/2, m-x.eta/2, m+(x.eta+a/S)/2,
            (p+a*p0)/2, (1+a)/2)

def check(L,x,table,tail=False):
    r,ml,mh,p,f = bounds(L,x,table,tail)
    require(0<ml<=mh and 0<f<1,'moment interval')
    tau = x.v-p
    require(0<tau<x.g and x.gl>=x.d,'slack')
    if L<28:
        var = x.g
    else:
        amax = Q(1,4)
        divisor = 4
        if L>=32:
            # Separate the odd displacements, then their nearest neighbors.
            divisor = 5
            delta = Q(1,2)-x.v
            h0 = (delta-x.s)/(delta**2+x.c)
            kmin = Q(36,100)
            lower = r-(delta-x.s)*mh
            require(lower>0 and x.u**2*lower**2>=2*kmin*mh**2,('kappa min',L))
            require(x.u**2*f**2<=2*(ml**2-Q(2,L)*h0**2),('kappa max',L))
            amax = max(Q(1,16)+Q(1,2*divisor), ((kmin/2)**2+(1-kmin/2)**2)/4)
        require(ml**2*(1-f)/f>=divisor/(x.c*L**2),('Fourier weight',L))
        # Apply the variance inequality to w*w-alpha delta_0.
        lam = Q(3,4)
        def cap(a):
            return (tau+(2*lam*a+lam**2*a*a)*x.g)/(2*lam-lam**2*(1-2*a))
        var = max(cap(0),cap(amax))
    require((x.gl-x.d)**2 >= tau*var,('covariance',L,tau,var))
    margin = r+min(2*x.s*m-x.d*m*m/2 for m in (ml,mh))-x.v
    require(margin>0,('contradiction',L,margin))
    return margin

def main():
    pi_check()
    require(TAIL%4==REF%4==0 and REF>TAIL>128,'sizes')
    print('U_0  d  first_L  last_L  worst_L  margin_floor_in_trillionths')
    for i,(low,u,d) in enumerate(RANGES):
        stop = RANGES[i+1][0] if i+1<len(RANGES) else TAIL
        require(0<low<stop and low%4==0,'range')
        if low==128:
            x = Params(low,u,d)
            table = [x.entry(j) for j in range(4*D+1)]
        margins = []
        for L in range(low,stop,4):
            if L<128:
                x = Params(L,u,d)
                table = SmallTable(x.entry)
            margins.append((check(L,x,table),L))
        gap,size = min(margins)
        print(x.u,x.d,low,stop-4,size,int(gap*S),flush=True)
    gap = check(TAIL,x,table,True)
    print(x.u,x.d,TAIL,'infinity','tail',int(gap*S))
    print('PASS. All sizes in 4N from 16 onward.')

if __name__=='__main__':
    main()
