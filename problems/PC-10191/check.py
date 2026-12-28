"""Targeted diagnostics only. No claims of controlled floating-point error."""
from math import sin, cos, pi, sqrt, fsum, gamma

def legendre(n):
    for j in range(1,n+1):
        x=cos(pi*(j-.25)/(n+.5))
        for _ in range(12):
            u,v=1.0,x
            for k in range(2,n+1):
                u,v=v,((2*k-1)*x*v-(k-1)*u)/k
            dv=n*(x*v-u)/(x*x-1)
            x-=v/dv
        yield x,2/(dv*dv*(1-x*x))

def solve(A,r):
    m=len(A)
    M=[a+[v] for a,v in zip(A,r)]
    for k in range(m):
        i=max(range(k,m),key=lambda j:abs(M[j][k]))
        M[k],M[i]=M[i],M[k]
        assert abs(M[k][k])>1.e-10
        M[k]=[z/M[k][k] for z in M[k]]
        for i in range(m):
            if i!=k:
                M[i]=[x-M[i][k]*y for x,y in zip(M[i],M[k])]
    return [row[-1] for row in M]

def speeds(r,c,n):
    x=[];w=[]
    for a,b in zip(r[::2],r[1::2]):
        for y,e in legendre(n):
            x.append((a+b+(b-a)*y)*.5)
            w.append(e*.5*(b-a))
    def k(a,b):return c/(pi*((a-b)**2+c*c))
    A=[[float(i==j)-k(a,b)*w[j] for j,b in enumerate(x)] for i,a in enumerate(x)]
    D=solve(A,[1.0]*len(x))
    U=solve(A,x)
    def value(y,f,y0):return y0+fsum(g*k(y,b)*h for g,b,h in zip(w,x,f))
    return [value(y,U,y)/value(y,D,1) for y in r]

def shape(n,c):
    r=[-2.,-1.,1.,2.]
    v=speeds(r,c,n)
    va=v[-1]
    T=2*pi/va
    assert abs(v[0]+v[3])+abs(v[1]+v[2])<1e-11 and 0<v[2]<v[3]
    # The total derivative of the speed under a uniform boost is one.
    eps=2.e-5
    V=[]
    for a in range(4):
        def speed(z):
            p=r[:];p[a]+=z
            return speeds(p,c,n)[-1]
        V.append((speed(eps)-speed(-eps))/(2*eps))
    assert abs(sum(V)-1)<1.e-9
    def Q(z):
        p=1536
        def integrand(t):
            x=z+va*t
            return -fsum(g*(cos(x-u*t)-cos(x))/u for g,u in zip(V,v))*(sin(x)-sin(z))/va
        return T/p*fsum(integrand(T*(j+.5)/p) for j in range(p))
    u,v0,p0=Q(0),Q(pi/2),Q(pi/4)
    d=(u+v0)/2
    A=(u-v0)/2;B=p0-d
    assert abs(Q(.31)-d-A*cos(.62)-B*sin(.62))<1.e-11
    # Direct harmonic coefficient after the transit integrals.
    pcheck=pi*V[3]; qcheck=0.
    for j in (1,2):
        t=v[j]/va
        f=V[j]/(2*t*(1-t)*(2-t))
        pcheck-=sin(2*pi*t)*f; qcheck+=(1-cos(2*pi*t))*f
    assert qcheck>0
    assert abs(pcheck/va**3-B)+abs(qcheck/va**3-A)<1.e-7
    # Solve f'=f''=0 on the branch through z=0, tau=-2B.
    z=0.;tau=-2*B
    for _ in range(8):
        f=tau*cos(z)-2*A*sin(2*z)+2*B*cos(2*z)
        g=-tau*sin(z)-4*A*cos(2*z)-4*B*sin(2*z)
        j=-tau*cos(z)+8*A*sin(2*z)-8*B*cos(2*z)
        det=-g*sin(z)-cos(z)*j
        if abs(f)+abs(g)<1.e-13:break
        z,tau=z+(f*sin(z)+g*cos(z))/det,tau+(f*j-g*g)/det
    assert abs(f)+abs(g)<1.e-11 and abs(j)>.1 and cos(z)>.8
    return T,A,B,z,tau,j

for c in (0.2,0.5,1.,2.,5.,20.,200.,2000.):
    h=shape(20,c)
    g=shape(32,c)
    assert max(abs(x-y) for x,y in zip(h,g))<1.e-6
    print('c, T, cos2, sin2, x*, tau*, cubic derivative',c,*(round(z,7) for z in g))
assert abs((g[0]/pi-1)*pi*c/2-1)<.002
assert abs(g[2]-pi/8)<.003

# The leading free resonant shape after rescaling B to one is
# sin(2x)-2sin(x)=-x^3+O(x^5) at zero. A smooth-enough window
# removes the other critical points for this quadrature.
def local(z):
    a=1.2
    n=10*z
    def g(x):
        return cos(z*(sin(2*x)-2*sin(x)))*(1-(x/a)**2)**6
    return z**(1/3)*(2*a/n)*fsum(g(a*(i+.5)/n) for i in range(n))
expected=sqrt(3)*gamma(1/3)/3
for z in (80,640,5120,40960):
    got=local(z)
    print('rescaled cubic integral',z,round(got,7),'target',round(expected,7))
assert abs(got-expected)<.001
