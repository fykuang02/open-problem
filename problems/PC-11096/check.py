"""PC-11096. Reactions of a local Maxwellian smooth-disk closure.
All numerical optimization here is a finite candidate calculation.
"""
from decimal import Decimal as D, getcontext
from itertools import product
from math import sqrt

getcontext().prec=45
BR=D("5.24")/18
ST=D("5.24")/D("15.80")
A=D(".50")
B=D(".75")
X=D(".5")
Y=D(".875")


def floor_line(m,x,g):
    """Return c,t and the coefficients u,v of f(q)=u q+v q^2."""
    z=g/m
    c=x*(z/(1+z)).sqrt()
    t=(1-x)/(x*z.sqrt())
    h=1/(2*(1+m))
    k=m*h
    sc=4*(2*(1+z)).sqrt()
    u=sc*(k/z.sqrt()-t*h)
    v=sc*(t*h*h*(1+1/z)-k*k*(1+z)/z.sqrt())
    return c,t,(D(0),u,v)


def value(row,q):
    w,u,v=row
    return w+q*(u+v*q)


def envelope(rows):
    """Minimize the maximum of quadratic polynomials on [1,2]."""
    candidates=[D(1),D(2)]
    for i,(w,u,v) in enumerate(rows):
        if v:
            candidates.append(-u/(2*v))
        for wj,uj,vj in rows[:i]:
            a,b,c=v-vj,u-uj,w-wj
            if not a:
                if b:
                    candidates.append(-c/b)
                continue
            ds=b*b-4*a*c
            if ds>=0:
                candidates.extend([(-b+sign*ds.sqrt())/(2*a) for sign in (-1,1)])
    return min((max(value(r,q) for r in rows),q)
               for q in candidates if 1<=q<=2)


def certificate(x=X,y=Y,low=A,high=B,cap=None):
    ca,ta,fa=floor_line(BR,x,low)
    cb,tb,fb=floor_line(BR,y,high)
    assert ta>tb>0
    r0=fb
    r1=tuple((ta*b-tb*a)/(ta-tb) for a,b in zip(fa,fb))
    if cap is not None:
        r0=tuple(cb*(u-(cap if i==0 else 0)) for i,u in enumerate(r0))
        factor=(ta-tb)/(ta/cb+tb/ca)
        r1=tuple(factor*(u-(cap if i==0 else 0)) for i,u in enumerate(r1))
    z,q=envelope([r0,r1,(D(0),)*3])
    loss=z if cap is None else cap
    err=D(0) if cap is None else z
    dl=max(D(0),(loss-value(fa,q)-err/ca)/ta)
    dh=min(D(1),(loss-value(fb,q)+err/cb)/tb)
    return z,q-1,dl,dh


def report():
    cap=1-D(".9")**2
    for low,high in [(A,B),(A,D(".80")),(D(".69"),D(".69"))]:
        for limit in (None,cap):
            z,e,dl,dh=certificate(low=low,high=high,cap=limit)
            assert dl<=dh+D("1e-35") and 0<=dl<=1
            # Check optimality witness in the original normalized cooling equations.
            DG=float(z if limit is None else limit)
            eps=float(0 if limit is None else z)
            pars=[sqrt(1-DG),sqrt(1-float(dl)),float(e)]
            assert F(float(BR),.5,float(low),*pars)<=eps+1e-12
            assert F(float(BR),.875,float(high),*pars)>=-eps-1e-12
            print('cuts',low,high,'D_G cap',limit,'bound, e_cross, D_H low/high',
                  *(round(float(u),10) for u in [z,e,dl,dh]))
            if limit is None:
                print('glass coefficient upper',float((1-z).sqrt()))
    for limit in (None,cap):
        print('local fraction sensitivity with cap',limit)
        cases=[]
        for x,y in product((D('.4'),D('.6')),(D('.8'),D('.95'))):
            z,e,dl,dh=certificate(x,y,cap=limit)
            print('corner',float(x),float(y),round(float(z),9))
            cases.append(z)
            assert dl<=dh+D('1e-35') and 0<=dl<=1
        if limit is None:
            print('max eG',float((1-min(cases)).sqrt()))
        else:
            print('min error',float(min(cases)))


def F(m,x,g,eg,eh,e):
    z=g/m
    h=(1+e)/(2*(1+m))
    k=m*h
    C=4*sqrt(2)
    return (x*(sqrt(z/(1+z))*(1-eg*eg)-C*k*(1-k*(1+z)))+
            (1-x)*(C*h*(1-h*(1+1/z))-(1-eh*eh)/sqrt(1+z)))


def ratio(m,x,eg,eh,e):
    lo,hi=1e-8,50.
    f=lambda g:F(m,x,g,eg,eh,e)
    assert f(lo)<0<f(hi)
    for _ in range(80):
        mid=(lo+hi)/2
        if f(mid)>0:
            hi=mid
        else:
            lo=mid
    return (lo+hi)/2


def compare():
    # Reference 2011 Table I reverses species order and reports T2/T1.
    table=[(1/3,.85,.85,.85,.86),(.2,.85,.85,.85,.76),
           (1/3,.7,.9,.8,.72),(1/3,.9,.7,.8,.91)]
    print("Table I comparison with theoretical column")
    for m,l,h,e,ref in table:
        prediction=ratio(m,.5,l,h,e)
        print(round(prediction,7),ref)
        assert round(prediction,2)==ref
    for name,m in [('steel',float(ST)),('brass',float(BR))]:
        pars=[(.9,.8,.85),(.8,.8,.85),(.9,.9,.85),(.9,.8,.75)]
        for x in (.5,.875):
            print(name,x,*(round(ratio(m,x,*p),7) for p in pars))
        g=.66 if name=='steel' else .69
        _,t,poly=floor_line(ST if name=='steel' else BR,X,D(str(g)))
        d_glass_only=value(poly,D('1.85'))+D('.36')*t
        d_metal_only=(D('.19')-value(poly,D('1.85')))/t
        print('self-only inverse eGG or implied D_H',sqrt(1-float(d_glass_only)),float(d_metal_only))
        assert d_metal_only<0
        assert abs(ratio(m,.5,sqrt(1-float(d_glass_only)),.8,.85)-g)<1e-12
        print('inverse at central equimolar, eG=.9 eH=.8')
        lo,hi=0.,1.
        for _ in range(65):
            mid=(lo+hi)/2
            if F(m,.5,g,.9,.8,mid)>0:
                lo=mid
            else:
                hi=mid
        assert abs(ratio(m,.5,.9,.8,hi)-g)<1e-12
        print('e_cross, gamma(.75), gamma(.875)',hi,
              ratio(m,.75,.9,.8,hi),ratio(m,.875,.9,.8,hi))


def extra():
    # Invert exact flatness at gamma=.69 and a chosen cross collision coefficient.
    m=float(BR)
    phi=.69/m
    h=1.7/(2*(1+m))
    k=m*h
    C=4*sqrt(2*(1+phi))
    dG=C*k*(1-k*(1+phi))/sqrt(phi)
    dB=C*h*(1-h*(1+1/phi))
    eg,eb=sqrt(1-dG),sqrt(1-dB)
    c,t,f=floor_line(ST,X,D(".66"))
    dS=(dG-float(value(f,D("1.6"))))/float(t)
    es=sqrt(1-dS)
    print('central targets witness eGG, eBB, eSS',eg,eb,es)
    assert abs(ratio(float(ST),.5,eg,es,.6)-.66)<1e-12
    for x in [.125,.25,.5,.75,.875]:
        assert abs(ratio(m,x,eg,eb,.7)-.69)<1e-12
    # Distinguish effective loss conventions for hypothetical smooth reference runs.
    for norm in [2/3,2/5]:
        Dg,Dh=.17/norm,.39/norm
        print('pure-collision conversion factor and eGG,eBB',norm,sqrt(1-Dg),sqrt(1-Dh))
    # Test original F against the polynomial reduction at different ratios.
    for mass,x,g,e in product([BR,ST],[X,Y,D('.60')],[A,B,D('.98')],[D(0),D('.7'),D(1)]):
        c,t,f=floor_line(mass,x,g)
        L=c*(D('.19')-t*D('.36')-value(f,1+e))
        assert abs(float(L)-F(float(mass),float(x),float(g),.9,.8,float(e)))<1e-13
    # Independent fine scan of the two nominal envelopes.
    ca,ta,fa=floor_line(BR,X,A)
    cb,tb,fb=floor_line(BR,Y,B)
    for cap in [None,D('.19')]:
        target=certificate(cap=cap)[0]
        a,b=map(float,(ta,tb))
        best=10.
        for i in range(20001):
            q=1+i/20000
            m1=sum(float(v)*q**j for j,v in enumerate(fa))
            m2=sum(float(v)*q**j for j,v in enumerate(fb))
            elim=(a*m2-b*m1)/(a-b)
            if cap is None:
                score=max(0.,m2,elim)
            else:
                score=max(0.,float(cb)*(m2-.19),
                          (a-b)*(elim-.19)/(a/float(cb)+b/float(ca)))
            best=min(score,best)
        assert -1e-12<=best-float(target)<1e-5
        print('grid excess',best-float(target))
    # Unconditioned relative moments of two Gaussian distributions in 2D.
    from math import pi
    for mass,x,g,e in product([float(BR),float(ST)],[.5,.875],[.5,.75,.98],[0.,.7,1.]):
        v=(g/mass,1.)   # component variances
        n=(x,1-x)
        M=(mass,1.)
        coeff=((.9,e),(e,.8))
        zeta=[0.,0.]
        for i,j in product(range(2),repeat=2):
            h=M[j]*(1+coeff[i][j])/(2*(M[i]+M[j]))
            S=v[i]+v[j]
            R=1.5*sqrt(2*pi)*S**1.5
            U=v[i]*R/S
            zeta[i]+=(8/3)*h*n[j]/v[i]*(U-h*R)
        test=(zeta[0]-zeta[1])/sqrt(pi*sum(v))
        assert abs(test-F(mass,x,g,.9,.8,e))<1e-13
    print('36 Gaussian moment identities passed')
    drift=float(certificate(cap=D('.19'))[0])-.04
    print('conditional transverse rms at unit hit rate and velocity rms',sqrt(1+drift)-1)
    print('PASS')


if __name__=='__main__':
    report()
    compare()
    extra()
