from mpmath import iv
iv.dps=45
I=iv.mpf
class J:
    def __init__(self,x,y=0,z=0):self.a,self.b,self.c=map(I,(x,y,z))
    def __add__(self,v):
        v=jet(v)
        return J(self.a+v.a,self.b+v.b,self.c+v.c)
    __radd__=__add__
    def __neg__(self):return J(-self.a,-self.b,-self.c)
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return (-self)+v
    def __mul__(self,v):
        v=jet(v)
        return J(self.a*v.a,self.b*v.a+self.a*v.b,self.a*v.c+self.b*v.b+self.c*v.a)
    __rmul__=__mul__
    def inv(self):return J(1/self.a,-self.b/self.a**2,(self.b**2-self.a*self.c)/self.a**3)
    def __truediv__(self,v):return self*jet(v).inv()
    def exp(self):return J(1,self.b,self.c+self.b**2/2)*iv.exp(self.a)
def jet(v):return v if isinstance(v,J) else J(v)
r=I(1)/3
a0=I(2)/9
e=iv.exp(I(6))
al=a0*(1-r)*(e-1)/(e+1)
w=12/(e-1/e)
den=al*(1-w)/a0
S=a0*((1-r*r)/(2*al)-1)
H=a0/al-S*(1/(1-r)+w/(1+r))/(1-w)
R=-a0*r/al+S*(1/(1-r)-w/(1+r))/(1-w)
c=H/R
assert R>0 and I('4.485')<c<I('4.486')
def ev(a,B):
    arr=[]
    for j in (1,-1):
        moments=[J(0) for _ in range(3)]
        for u in (0,2):
            d=J(0,u,j*u/(2*a0))
            y=(1+d)*j
            z=(d*(-3*c)-d*d*B).exp()*(j*r)
            m=[(-y/a).exp()-(-z/a).exp(),y-z,y*y-z*z]
            moments=[x+t/2 for x,t in zip(moments,m)]
        arr.append(moments)
    pos,neg=arr
    p=-neg[0]/(pos[0]-neg[0])
    _,v,g=[p*x+(1-p)*y for x,y in zip(pos,neg)]
    return a*v-al,a*(g/(2*al)-1)
for B in (0,10000):
    a1=-ev(J(a0),B)[0].b/den
    a2=-ev(J(a0,a1),B)[0].c/den
    err,t=ev(J(a0,a1,a2),B)
    assert all(0 in z for z in (err.a,err.b,err.c,t.b))
    if B==0:initial=t.c
    else:assert t.c<0 and 0 in t.c-initial+2*r*B*R
    k=int(float(t.c.mid))
    assert k-1<t.c<k+1
    print(B,'K between',k-1,k+1)
print('threshold bracket 4.485 to 4.486, finite negative slope passed')
