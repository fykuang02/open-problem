"""Trace bounds for the crossing orbit. Requires only Python."""
from fractions import Fraction as F
from math import factorial as fact

def approx(a):
    c=sum((-1)**j*a**(2*j)/fact(2*j) for j in range(16))
    s=sum((-1)**j*a**(2*j+1)/fact(2*j+1) for j in range(16))
    assert a<1 and F(1,fact(32))<F(1,10**30)
    return round(c*10**17),round(s*10**17)
P=F(3552903116536988,10**15)
a=F(604150450096365735,10**18)
p,q=approx(a)

def tr(n):
    L=3*n
    mask=(1<<L)-1
    def words(m,k,v):
        if k>=m:
            if not (v&1 and v>>(m-1)):
                yield v
            return
        yield from words(m,k+1,v)
        yield from words(m,k+2,v+(1<<k))
    owner={}
    basis=[]
    w=[]
    for v in words(L,0,0):
        if v in owner:continue
        i=len(basis)
        basis.append(v)
        u=v
        j=0
        while u not in owner:
            owner[u]=i
            u=(u>>3)|((u&7)<<(L-3))
            j+=1
        w.append(j)
    assert sum(w)==len(owner)
    out=[]
    start=[]
    for v in basis:
        z=1
        for i in range(0,L,3):
            z*= {0:p,2:q,4:-q}.get((v>>i)&7,0)
        start.append(z)
        row=[]
        for i in range(L):
            if (v>>((i-1)%L))&1 or (v>>((i+1)%L))&1:continue
            index=owner[v^(1<<i)]
            # G has sign - for an up flip
            row.append(index+(len(basis) if (v>>i)&1 else 0))
        out.append(row)
    v=start
    norm=sum(t*z*z for t,z in zip(w,v))
    assert norm==(p*p+2*q*q)**n
    top=5*L+10
    vals=[]
    for j in range(top+1):
        vals.append(sum(t*z*z for t,z in zip(w,v)))
        if j<top:
            vec=v+[-z for z in v]
            v=[sum(map(vec.__getitem__,row)) for row in out]
    acc=F(vals[-1])
    for j in reversed(range(top)):
        acc=vals[j]-P*P*acc/((2*j+1)*(2*j+2))
    err=F((P*L)**(2*top+2),fact(2*top+2))
    assert err<F(1,10**12)
    r=acc/norm
    print(n,"amplitude times 10^10, nearest integer",round(r*10**10),flush=True)
    return r

def certificates():
    u,v=tr(6),tr(9)
    d=F(1,10**10)
    a,b=F(9796,10000),F(9945,10000)
    S=F(128,100000)
    for R,lo,hi in [(19500,98454,98646),(8100,98524,98576),(7850,98526,98574)]:
        R=F(R,10**6)
        lo,hi=F(lo,10**5),F(hi,10**5)
        B=(18*S**2/2+S**3/6)/a**2
        assert R**2 >= (max(abs(u-a*a),abs(u-b*b))+d)**2+4*B
        assert v-d>lo**3 and (v-d-lo**3)**2>=R**3
        assert hi**3>v+d and (hi**3-v-d)**2>=R**3
        a,b=lo,hi
    # -log x between partial series and geometric majorant on tail
    def l(x):
        return sum((1-x)**i/i for i in range(1,5))
    assert F(2,9)*l(b)>F(319,100000)
    assert F(2,9)*(l(a)+(1-a)**5/a)<F(331,100000)
    print("lambda in",a,b,"rate in (0.00319, 0.00331)")
    for lmin,e,C,z,L,D,m,dt in [
        ('0.979','0.036','4.20','0.88','0.00545','0.008',3,'0.00000001'),
        ('0.895','0.531','40.14','0.80','0.0208','0.068',5,'0.0000000000001')]:
        lmin,e,C,z,L,D,dt=map(F,(lmin,e,C,z,L,D,dt))
        mass=70 if m==3 else 2450
        radius=F(4,100)
        frac=1-D/z-L/(z*(z-e)*(lmin-e))
        assert frac>0
        old=1/(z-e)+C*z/((z-e)**2*frac*radius)
        new=old*(1+mass/z)+1/z
        assert lmin-radius>z
        gain=new*mass*(6*m+1)*dt
        assert gain < 1
        print("power",m,"perturbation product <",int(gain*1000+1)/1000)
certificates()
