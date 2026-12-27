"""Exact shell geometry versus the predicted quintic angular limit."""
import mpmath as mp
mp.mp.dps = 115
x,y,z = map(mp.mpf, ('1','2','1.5'))
s = x+y
w0 = s-z
nu = z**5+w0**5-x**5-y**5
u = mp.mpf(40)

def reduced(cos_phi):
    A = mp.sqrt(2*x*y*u/s)
    B = mp.sqrt(2*z*w0*(u+nu)/s)
    def T(v,b):
        r = abs(x-v)
        angle2 = (A/x)**2+(b/v)**2-2*A*b*cos_phi/(x*v)
        return r/(2*(x*v*angle2/(2*r)+max(x,v)**5-min(x,v)**5-r**5))
    return [s/(2*(u+s**5-x**5-y**5)),T(z,B),T(w0,-B)]

def exact(eps,coeff,cos_phi):
    d = eps**4*mp.log(1/eps)
    def E(v):
        return v+eps**4*(coeff*v**3-v**5*mp.log(1/(eps*v)))
    w = mp.findroot(lambda v:E(z)+E(v)-E(x)-E(y),w0)
    p = s-d*u
    assert max(abs(x-y),abs(z-w)) < p < min(s,z+w)
    a = (p*p+x*x-y*y)/(2*p)
    b = (p*p+z*z-w*w)/(2*p)
    A = mp.sqrt(x*x-a*a)
    B = mp.sqrt(z*z-b*b)
    def T(v,c,t):
        l = mp.sqrt(x*x+v*v-2*(a*c+A*t*cos_phi))
        return d*l/(2*(E(l)-abs(E(x)-E(v))))
    return [d*p/(2*(E(x)+E(y)-E(p))),T(z,b,B),T(w,p-b,-B)]

for coeff in (-1,0,1):
    for cos_phi in [mp.mpf('-.45'),mp.mpf('0'),mp.mpf('.6')]:
        lim = reduced(cos_phi)
        errs = []
        for power in (4,8,16):
            val = exact(mp.mpf(10)**(-power),coeff,cos_phi)
            errs.append(max(abs(a/b-1) for a,b in zip(val,lim)))
        assert errs[0]>errs[1]>errs[2] and errs[-1]<mp.mpf('.09')
        print('cubic',coeff,'cos',float(cos_phi),'relative errors',[mp.nstr(e,4) for e in errs])
L = reduced(0)
assert abs(L[0]-L[1]-L[2])>mp.mpf('.001')
print('signed reduced amplitude',mp.nstr(L[0]-L[1]-L[2],12))
