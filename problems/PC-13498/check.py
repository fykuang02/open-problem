import numpy as np
from scipy.integrate import quad
from functools import reduce
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])/2
def spin(n,j):
    return np.array([reduce(np.kron,[p if i==j else np.eye(2) for i in range(n)]) for p in P])
for n in (3,4):
    A=sum(spin(n,j) for j in range(3))
    B=spin(n,3) if n==4 else 0*A
    H=sum(x@x for x in (A+B))/2
    e,v=np.linalg.eigh(H)
    ns=(e<e.min()+1.e-9).sum()
    assert ns==(2 if n==4 else 4)
    U=-4/3*sum(x@y for x,y in zip(A,B))
    assert np.allclose(U@v[:,:ns],(n==4)*v[:,:ns])
    print('spins, multiplicity, magnetic gap',n,ns,round(e[ns]-e[0],6))
def F(v):
    u=np.exp(-abs(v))
    return v*v*u/(1+u)**2
def heat(n,T):
    s=-np.log1p(-n)
    stop=int(1+max(45/s,8*np.sqrt(np.pi/(s*T))))
    total=0.
    for l in range(1,stop+1):
        k=np.arange(1+l%2,min(l+1,int(1+45*T*(l+1))),2)
        total+=np.exp(-s*l)*2*F(2*np.sin(np.pi*k/(2*(l+1)))/T).sum()
    return n*n*total
def scale(x):
    def fn(w):
        if w/x>48:return np.exp(-w)*w*np.pi**2/6 # continuum approximation only very far in the mode sum
        return np.exp(-w)*x*F(np.arange(1,3601)*x/w).sum()
    return quad(fn,0,55,epsabs=1.e-9,limit=250)[0]
for x in (.1,1.,4.,12.):
    n=.002
    T=-np.pi*np.log1p(-n)/x
    a,b=np.pi*heat(n,T)/T,scale(x)
    print('x, truncated run sum scaled, limit',x,round(a,7),round(b,7))
    assert abs(a-b)<.075
assert abs(scale(.01)-np.pi**2/6)<.0002
n=.13
lead=-2*np.sqrt(-np.pi*np.log1p(-n))
for T in (.01,.001,.0001):
    print('fixed n, T, rescaled log heat, limiting slope',n,T,round(np.sqrt(T)*np.log(heat(n,T)),6),round(lead,6))
# The indicator law in model A. Compute its energy variance both by
# total variance and by differentiating its partition function.
from itertools import product
from scipy.special import logsumexp
N=8
J=7.
idx=np.arange(N)
cuts=np.array(list(product([0,1],repeat=N)))
def solve_table(beta):
    table=[]
    for h in cuts:
        # Two specified cells have the fourth spin absent.
        spectra=[]
        for i,b in enumerate(h):
            if i in (1,6):
                levels=[1.5*J]*4 if b else [0.,0.]
            else:
                levels=[J]*3+[3*J]*5 if b else [0.,J,J,J]
            spectra.append(np.array(levels))
        edges=idx[h==1].tolist()
        for i,j in zip([-1]+edges,edges+[N]):
            if j-i>1:
                eps=2*np.cos(np.pi*np.arange(1,j-i)/(j-i))
                spectra.extend(np.array([0.,x]) for x in eps)
        logp=mean=var=0.
        for x in spectra:
            # Small local spectra, stable at the tested beta values.
            z=np.exp(-beta*x)
            xbar=x@z/z.sum()
            logp+=np.log(z.sum())
            mean+=xbar
            var+=((x-xbar)**2)@z/z.sum()
        table.append([logp,mean,var])
    lp,u,v=np.array(table).T
    logZ=logsumexp(lp)
    prob=np.exp(lp-logZ)
    varbetween=prob@((u-prob@u)**2)
    infl=np.zeros((N,N))
    dirichlet=0.
    for i in range(N):
        flag=1<<(N-1-i)
        env=np.where(cuts[:,i]==0)[0]
        pair=prob[env]+prob[env+flag]
        a=prob[env+flag]/pair
        dirichlet+=np.sum(pair*a*(1-a)*(u[env]-u[env+flag])**2)
        cp=np.zeros(len(cuts))
        cp[env]=a
        for j in range(N):
            if i!=j:
                infl[i,j]=np.max(abs(a-cp[env^(1<<(N-1-j))]))
    eta=infl.sum(axis=0).max()
    assert eta<.5 and varbetween<=dirichlet/(1-eta)+1e-12
    return logZ,(prob@v+varbetween),varbetween,eta
beta=1.5
logZ,var,between,eta=solve_table(beta)
h=.0003
diagnostic=(solve_table(beta+h)[0]+solve_table(beta-h)[0]-2*logZ)/h**2
assert abs(diagnostic-var)<2.e-6
print('A, thermal break test, total variance / between / influence',*(format(x,'.6g') for x in (var,between,eta)))
