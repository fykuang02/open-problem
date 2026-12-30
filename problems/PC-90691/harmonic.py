"""Exact check of the fourth harmonic using a sparse polynomial quotient."""
from collections import Counter
from fractions import Fraction
from itertools import product


def check(x):
    if not x:
        raise ArithmeticError("failed fourth-harmonic check")


class Poly:
    # Exponents X,Y,d,p,L,sqrt(2), with X^3=Y^3=0 and sqrt(2)^2=2.
    zero=(0,)*6

    def __init__(self,v):
        if isinstance(v,dict):
            self.t={k:w for k,w in v.items() if w}
        elif isinstance(v,Poly):
            self.t=v.t
        else:
            self.t={self.zero:Fraction(v)} if v else {}

    def __eq__(self,b):
        return self.t==Poly(b).t

    def __add__(self,b):
        t=Counter(self.t)
        t.update(Poly(b).t)
        return Poly(t)

    __radd__=__add__

    def __sub__(self,b):
        return self+(-Poly(b))

    def __rsub__(self,b):
        return Poly(b)+(-self)

    def __neg__(self):
        return Poly({k:-w for k,w in self.t.items()})

    def __mul__(self,b):
        t=Counter()
        for i,c in self.t.items():
            for j,v in Poly(b).t.items():
                if i[0]+j[0]>2 or i[1]+j[1]>2:
                    continue
                k=tuple(a+r for a,r in zip(i,j))
                t[k[:5]+(k[5]%2,)]+=c*v*2**(k[5]//2)
        return Poly(t)

    __rmul__=__mul__

    def __truediv__(self,i):
        return self*Fraction(1,i)

    def __pow__(self,n):
        check(type(n) is int and n>=0)
        v=Poly(1)
        for _ in range(n):
            v=v*self
        return v

    def pick(self):
        return Poly({(0,0)+k[2:]:v for k,v in self.t.items() if k[:2]==(2,2)})


def power(f,q):
    # Generalized binomial series in the nilpotent ideal (X,Y).
    z=f-1
    check(all(k[0]+k[1]>0 for k in z.t))
    out=term=Poly(1)
    for i in range(4):
        term=term*z*(q-i)/(i+1)
        out+=term
    return out


def fourth():
    X,Y,d,p,L,sq=[Poly({tuple(int(i==j) for i in range(6)):Fraction(1)})
                  for j in range(6)]
    check(sq**2==2)
    V=(1-X)*(1-Y)
    W=(1+X)*(1+Y)
    W12=power(W,Fraction(1,2))
    V12=power(V,Fraction(1,2))
    check(W12**2==W and V12**2==V)
    C=(2-W12)*power(V,Fraction(-1,2))
    A=2+W12
    root=2*sq*power((A**2-V)/8,Fraction(1,2))
    check(root**2==A**2-V)
    rr=V12*power((3-2*sq)*(A+root),-1)
    check((3-2*sq)*rr*(A+root)==V12)
    weight=power(V,-p/2)*power(rr,d)
    check((C-1)**3==0)
    legs=[weight,weight*(C-1)*L/2,weight*(C-1)**2*L*(L-2)/16]
    s=sq*d-p
    b=s**2-s+p
    check(legs[0].pick()*128==2*b**2)
    check(legs[1].pick()*128==L*(-4*s**2+4*s+4*p+2))
    check(legs[2].pick()*128==3*L*(L-2))
    c=sum(legs).pick()*128
    rhs=2*(b-L)**2+L**2+4*(2*p-1)*L
    check(c==rhs and c!=rhs-2*L**2)
    check(power(V,-p/2).pick()*64==p**2*(p+2)**2)
    # Independent wrong-angle check.
    wrong=(2-W12)*V12
    check((weight*(1+L*(wrong-1)/2+L*(L-2)*(wrong-1)**2/16)).pick()*128!=rhs)
    print("fourth harmonic",len(c.t),"symbolic coefficients, 3 Legendre terms, 2 mutations rejected")


def folded():
    # Every orbit sign is enumerated. The filter must use both antipodal pairs.
    values={}
    bad=0
    for a,b,c,d in product((1,-1),repeat=4):
        u=[(a+b+c+d)//2,(a+b-c-d)//2,(a-b+c-d)//2,(-a+b+c-d)//2]
        x,y,z,w=[t*t for t in u]
        check(2*(a*d+b*c)==x-y-z+w)
        m=tuple(abs(t) for t in u)
        values.setdefault(m,set()).add(a*d)
        bad+=2*(a*d+b*c)!=x-y+z-w
    check(any(len(v)>1 for v in values.values()) and bad)
    print("antipodal fold",len(values),"types,",bad,"wrong sign detections")


if __name__=="__main__":
    fourth()
    folded()
