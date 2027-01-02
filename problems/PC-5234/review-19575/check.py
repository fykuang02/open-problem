"""Unitary partial-wave check and plot-scale arithmetic. Only standard library."""
from math import pi,sin,atan,cos,sqrt
from cmath import exp
def partial(h):
    delta=atan(h)
    amp=lambda z:sin(z)*exp(1j*z)
    def w(t):
        return abs(1j+amp(delta)*exp(1j*t)+amp(-delta)*exp(-1j*t))**2
    n=96
    u=[2*pi*i/n for i in range(n)]
    return sum(w(t)*(1-exp(-1j*t)) for t in u)/n
def F(h):return 2*h/(1+h*h)
for h in (-13,-3,-.5,-.3,0,.3,.5,1,3,13):
    r=partial(h)
    assert abs(r-1-1j*F(h))<1e-12
for v in (.1,.2,.5,1,2):
    ratio=(.75*partial(v).imag-.25*partial(3*v).imag)/partial(v).imag
    assert abs(ratio-6*v*v/(1+9*v*v))<1e-11
    print('B/B0 and Hall resistivity ratio',v,round(ratio,6))
print('x, T, X_a, Y_a, X_c, Y_c, R, predicted Y_a at R=0.6')
for x,u,v,p,q in ((277.5,498,944,576,849),(285.5,487,945,550,882),
                    (301.5,493,901,535,903),(309.5,503,876,554,894)):
    Xa=(662-u)*90/216
    Xc=(662-p)*90/216
    Ya=-(v-749)*2/215
    Yc=-(q-749)*2/215
    R=Ya/Yc*(Xc/Xa)**2
    print(*(round(k,5) for k in (x,(x-252)*120/255,Xa,Ya,Xc,Yc,R,.6*Yc*(Xa/Xc)**2)))
    if x==285.5:
        alpha=-Yc/Xc**2
        print('skew-center transport fractions a,c',alpha*Xa,alpha*Xc)
        assert .58<R<.62 and 0<alpha*Xc<alpha*Xa<1
# Uniformly scaled fields, independent units in Fig.4.
y_a=-(846-787)*1.5/(969-787)/2
y_c=-(930-787)*1.5/(969-787)
print('Eu-LSCO T, Y_a/T, Y_c/T, nominal X_a/X_c ceiling',
      (801.5-780)*80/250,y_a,y_c,sqrt((y_a/y_c)/.6))

print('Fig.4: signed electronic part/temperature, conditional longitudinal ratio')
for e in (-.2,0.,.2):
    q=sqrt(abs(y_a/(y_c-e))/.6)
    print(e,round(q,6))
    assert (q>sqrt((y_a/y_c)/.6))==(e<0)
print('Fig.4: h, low, high nominal magnitude ceilings and longitudinal ceilings')
for h in (0,2,5):
    lo=(59-h)/(2*(143+h)); hi=(59+h)/(2*(143-h))
    print(h,*(round(z,6) for z in (lo,hi,sqrt(lo/.6),sqrt(hi/.6))))
print('Fig.3: x, h, lower and upper R sensitivity endpoints')
for x,u,v,p,q in ((277.5,498,944,576,849),(285.5,487,945,550,882),
                    (301.5,493,901,535,903),(309.5,503,876,554,894)):
    for h in (2,5):
        def high(t):
            return (v-749+t)/(q-749-t)*((662-p+t)/(662-u-t))**2
        print(x,h,round(high(-h),6),round(high(h),6))
