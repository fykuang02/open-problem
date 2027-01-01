"""Pointwise checks on an interacting periodic lattice and Gaussian Wick test."""
from cmath import exp
from math import pi, sin

N=7
V=N*N
K,u,a,T=1.7,.8,1.1,.7
lm,nu,ze=.22,-.7,.31
sites=[(i,j) for i in range(N) for j in range(N)]
edges=[((i,j),((i+di)%N,(j+dj)%N)) for i,j in sites for di,dj in [(1,0),(0,1)]]
def div(c):
    h={p:0 for p in sites}
    for (i,j),v in zip(edges,c):
        h[i]+=v
        h[j]-=v
    return h
def lap(f):
    return div([f[j]-f[i] for i,j in edges])
def wave(p):
    return {x:exp(-2j*pi*sum(a*b for a,b in zip(p,x))/N) for x in sites}
def w(p):
    return 4*sum(sin(pi*j/N)**2 for j in p)

phi={x:sin(7*x[0]+3*x[1]**2) for x in sites}
phi2={x:t*t for x,t in phi.items()}
U={x:.5*a*t*t+.25*u*t**4 for x,t in phi.items()}
dU={x:a*t+u*t**3 for x,t in phi.items()}
l=lap(phi)
l2=lap(phi2)
E={x:dU[x]-K*l[x] for x in sites}
ch=lap({x:(lm+nu)*l2[x]/2-lm*phi[x]*l[x] for x in sites})
cw=lap({x:-(lm*phi[x]*dU[x]+ze*U[x])/K for x in sites})
j0=div([.5*(l[i]+l[j])*(phi[j]-phi[i])-u*(phi[j]+phi[i])*(phi[j]-phi[i])**3/(4*K) for i,j in edges])
j1=div([.5*(E[i]+E[j])*(phi[j]-phi[i]) for i,j in edges])
r=lap({x:(lm+nu)*l2[x]/2+lm*phi[x]*E[x]/K for x in sites})
assert max(abs(ch[x]-cw[x]-r[x]-ze*(j0[x]+j1[x]/K)) for x in sites)<1e-11

# At u=0, compute E[Xq Xr Bp] by contracting each real-space bilinear
# with the two Fourier modes. The disconnected contraction vanishes at p != 0.
def charge(p):
    return T/V/(a+K*w(p))
count=0
for p in [(1,0),(2,3),(-2,0)]:
    for q in sites:
        h=tuple(-i-j for i,j in zip(p,q))
        fp=wave(p)
        def contracted(q,h):
            f=wave(q)
            g=wave(h)
            xi={x:charge(q)*f[x] for x in sites}
            y={x:charge(h)*g[x] for x in sites}
            ly=lap(y)
            en={x:a*y[x]-K*ly[x] for x in sites}
            zz=div([.5*(en[i]+en[j])*(xi[j]-xi[i]) for i,j in edges])
            lxy=lap({x:xi[x]*y[x] for x in sites})
            bb=lap({x:(lm+nu)*lxy[x]/2+lm*xi[x]*en[x]/K for x in sites})
            return sum(fp[x]*(bb[x]+ze*zz[x]/K) for x in sites)/V
        measured=contracted(q,h)+contracted(h,q)
        predicted=(lm+nu)*w(p)**2*charge(q)*charge(h)-T/(K*V)*(
            (lm+ze/2)*w(p)*(charge(q)+charge(h))+ze/2*(w(h)-w(q))*(charge(h)-charge(q)))
        assert abs(measured-predicted)<1e-14
        count+=1
print("quartic drift decomposition passed at",V,"sites")
print("Gaussian Wick checks at unscaled s=z=0",count)
