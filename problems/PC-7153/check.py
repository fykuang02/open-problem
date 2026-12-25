"""Check the local collision charts independently with a scalar root solver."""
import math
from scipy.optimize import brentq

for d in (0.08,0.23,0.4,0.49):
    def u(x): return 1-2*d*math.cos(x)
    def w(x): return math.sqrt(u(x))
    def v(x): return d*math.sin(x)/w(x)
    def a(x): return (d*math.cos(x)-v(x)**2)/w(x)
    r=2*d/(1+math.sqrt(1-4*d*d))
    e=math.acos(r)
    count=0
    for x in (0.,math.pi,e*.25,e*.6,-e*.45,(e+math.pi)/2,-2.6,math.pi/2):
        if x==0: y=math.pi
        elif x==math.pi: y=0.
        else: y=math.copysign(math.acos((1-(1-4*d*d)/u(x))/(2*d)),x)
        assert abs(v(x)-v(y))<1e-12
        assert abs(a(x)-(u(y)-u(x))/(4*w(x)))<1e-12
        assert a(x)+a(y)>0 and a(x)*a(y)<0
        for h in (1e-5,-1e-5):
            z=x+h
            def sec(k):
                # Rationalize omega(k+h)-omega(k).
                return 4*d*math.sin(k+h/2)*math.sin(h/2)/(h*(w(k+h)+w(k)))
            Y=brentq(lambda q:sec(q-h)-sec(x),y-0.02,y+0.02,xtol=5e-15)
            t=Y-h
            assert abs(w(x)+w(Y)-w(z)-w(t))<1e-12
            speeds=sorted(map(v,(x,Y,z,t)))
            assert min(b-a for a,b in zip(speeds,speeds[1:]))>1e-10
            assert abs((v(Y)-v(x))/h-(a(x)+a(y))/2)<2e-4
            count+=1
    for x in (e,-e):
        y=math.pi-x
        z,t=-x,math.pi+x
        assert abs(w(x)+w(y)-w(z)-w(t))<1e-12
        assert len(set(round(v(q),12) for q in (x,y,z,t)))==4
    print("delta",d,"regular",count,"extremal",2,"OK")
    # Perturb the nontrivial resonance at the extremal velocity.
    for eps in (-1e-5,1e-5):
        def W(x): return w(x)+eps*(math.sin(3*x)+math.cos(2*x))
        def V(x): return v(x)+eps*(3*math.cos(3*x)-2*math.sin(2*x))
        for x in (e,-e):
            z=-x
            old=math.pi-x
            Y=brentq(lambda y:W(x)+W(y)-W(z)-W(x+y-z),old-.01,old+.01,xtol=5e-15)
            t=x+Y-z
            assert abs(W(x)+W(Y)-W(z)-W(t))<1e-12
            speeds=sorted(map(V,(x,Y,z,t)))
            assert min(b-a for a,b in zip(speeds,speeds[1:]))>1e-5
    print("non-even perturbations at extremal charts",4,"OK")
