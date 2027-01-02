"""Exact constants and deterministic frozen-kernel tests, not a long-time integration."""
from fractions import Fraction as R
from math import comb, erfc, factorial, pi, sqrt
import numpy as np

# u = exp(x) converts every initial force integral to an ordinary
# polynomial integral. Expand in monomials and integrate exactly.
def poly(p, q):
    return sum((R((-1)**j * comb(q,j), p+j+1) for j in range(q+1)), R(0))

lam,T=R(2),R(5)
A=4*R(1,4)*R(3,4)**3
assert A==R(27,64)
assert 4*poly(1,3)-poly(0,4)==0
assert poly(0,8)==R(1,9)
assert 16*poly(2,6)==R(4,63)
assert lam*16*poly(2,6)==R(8,63)
# int_0^infty z^n erfc(sqrt(z)) dz by exchanging the two integrals.
def erfc_moment(n):
    return R(factorial(2*n+2), (n+1)*4**(n+1)*factorial(n+1))
assert erfc_moment(0)==R(1,2) and erfc_moment(1)==R(3,8)
q=R(1,3)
critical=q/(6*(1+q)**4)
assert lam*A*A/T**2 < critical==R(9,512)
c=T/(4*(1+q)**2)
lower=T/(1+q)**2
upper=(T+lam/(2*c))/(1-q)**2
assert lower==R(45,16) and upper==R(289,20)
print("exact: A, N00, kappa slope, threshold, displacement rates",
      *(str(v) for v in [A,lam*poly(0,8),16*lam*poly(2,6),critical,lower,upper]))

# Freeze nonstationary positive inputs. Use a left-rule grid, in which
# G[i,j] takes a unit increment on step j to the value at node i.
m=30
dt=0.06
time=np.arange(m+1)*dt
t=time[:-1]
K=np.tril(.31*np.exp(-abs(t[:,None]-t[None,:]))/(1+t[:,None]),-1)
N=.18*np.exp(-1.3*abs(t[:,None]-t[None,:]))+.35*np.outer(np.cos(t),np.cos(t))
assert np.linalg.eigvalsh(N).min()>0
def propagate(K):
    g=np.zeros((m+1,m))
    for i in range(m):
        g[i+1]=g[i]+dt**2*(K[i,:i]@(g[:i]-g[i]))
        g[i+1,i]+=1
    return g

G=propagate(K)
assert G.min()>=0 and G.max()<=1+1.e-14
assert G[1,0]==1 and G[-1,0]<1
# A step-0 increment is NOT the initial homogeneous history.
def cov(g,noise):
    return g@(2*float(T)*dt*np.eye(m)+dt**2*noise)@g.T
Gfree=propagate(np.zeros_like(K))
Qfree=cov(Gfree,np.zeros_like(N))
assert np.allclose(Qfree/2,float(T)*np.minimum.outer(time,time))
assert np.allclose(Gfree/2,np.tri(m+1,m,-1)/2)
Q=cov(G,N)
mu=dt**2*np.tril(np.cumsum(K,axis=1),-1)
E=np.eye(m)+mu
assert np.allclose(E@np.diff(G,axis=0),np.eye(m))
qgrid=max(mu.sum(0).max(),mu.sum(1).max())
assert np.linalg.norm(mu,2)<=qgrid<1
P=np.linalg.inv(E)
increment_error=0.
for i in range(m):
    for j in range(i+1,m+1):
        psi=P[i:j].sum(0)
        rate=(float(T)*dt*(psi@psi)+dt**2*(psi@N@psi)/2)/(time[j]-time[i])
        direct=(Q[j,j]+Q[i,i]-2*Q[i,j])/(2*(time[j]-time[i]))
        increment_error=max(increment_error,abs(rate-direct))
        assert float(T)/(1+qgrid)**2-1.e-12 <= rate
        assert rate <= (float(T)+dt*np.linalg.norm(N,2)/2)/(1-qgrid)**2+1.e-12
assert increment_error<1.e-10
print("frozen K,N: q_grid and maximum increment-rate discrepancy",qgrid,increment_error)

# Independently integrate the two tilted half-spaces for a pair of
# times. Under the exponential tilts the means are evaluated from Q.
nodes,weights=np.polynomial.legendre.leggauss(64)
def tail(lo):
    z=(11-lo)*nodes/2+(11+lo)/2
    return (11-lo)/2*(weights@np.exp(-z*z/2))/sqrt(2*pi)
for i,j in [(0,m),(4,13),(10,11),(15,29)]:
    C=Q[np.ix_([i,j],[i,j])]
    delta=(C[0,0]+C[1,1]-2*C[0,1])/2
    value=0.
    for k in range(2):
        mean=np.diag(C)/2-C[:,k]
        value+=tail((mean[1-k]-mean[k])/sqrt(2*delta))
    assert abs(value-erfc(sqrt(delta)/2))<1.e-12

# Verify stiffness closure for each of several prescribed free paths
# individually. Thermal averaging is unnecessary for this identity.
def force(h):
    u=np.exp(np.minimum(h,0.))
    return (1-u)**4,4*u*(1-u)**3
def solve(x,z,p):
    # Direct time stepping with the difference generator, without G.
    w=np.zeros((len(x),m+1))
    a=np.zeros((len(x),m))
    for i in range(m):
        f,a[:,i]=force(x+z[i]+w[:,i]-p[i])
        w[:,i+1]=w[:,i]+dt*f+dt**2*((w[:,:i]-w[:,i,None])@K[i,:i])
    return x+z[-1]+w[:,-1],a

def response(a):
    # Adjoint of h=x+Z+dt G F(h-P). Last-row impulse derivatives.
    r=np.zeros_like(a)
    for j in range(m-1,-1,-1):
        r[:,j]=dt*a[:,j]*(G[m,j]-r[:,j+1:]@G[j+1:m,j])
    return r

def panel(n):
    # Integration in x against e^x on [-36,12], panel width 1/n.
    node,wt=np.polynomial.legendre.leggauss(16)
    x=(-36+(np.arange(48*n)[:,None]+(1+node)/2)/n).ravel()
    return x,np.tile(wt/(2*n),48*n)*np.exp(x)

zero=np.zeros(m)
direction=np.cos(3*t)+.19
eps=2.e-6
for z in [np.zeros_like(time),.5*np.diag(Q)+1.7*np.sin(4*time),
          -.8*time+1.1*np.sin(6*time)]:
    assert z[0]==0 and z.min()>-12
    probes=np.linspace(-7,.8,40)
    end,a=solve(probes,z,zero)
    rr=response(a)
    # Independently propagate all impulses with the additional damping
    # and check the factor dt * V(m,j+1) * a_j in the retarded source.
    for row,target in zip(a,rr):
        V=np.zeros_like(G)
        for i in range(m):
            V[i+1]=(1-dt*row[i])*V[i]+dt**2*(K[i,:i]@(V[:i]-V[i]))
            V[i+1,i]+=1
        assert V.min()>=-1.e-13 and (V-G).max()<1.e-13
        assert abs(dt*V[-1]*row-target).max()<1.e-13
    dP=(solve(probes,z,eps*direction)[0]-solve(probes,z,-eps*direction)[0])/(2*eps)
    dX=(solve(probes+eps,z,zero)[0]-solve(probes-eps,z,zero)[0])/(2*eps)
    err=max(abs(dP-rr@direction).max(),abs(dX-(1-rr.sum(1))).max())
    assert err<5.e-8
    x,wt=panel(24)
    end,a=solve(x,z,zero)
    ff,aa=force(end)
    r=response(a)
    lhs=float(lam)*(wt@(aa-ff))
    rhs=float(lam)*(wt@(aa*r.sum(1)))
    assert abs(lhs-rhs)<1.e-8
    print("path end, stiffness, integrated kernel, abs gap, response FD error",
          z[-1],lhs,rhs,abs(lhs-rhs),err)
print("Frozen-input checks passed. No inference of convergence from this grid.")
