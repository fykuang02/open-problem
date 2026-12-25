"""Compare a wave-function partial trace with two tilted 2x2 transfers."""
import itertools
import numpy as np

d = 2
def direct(ell,t,p):
    # Keep all initial pairs with an end inside or between the two split windows.
    # The outside L end of pair i exits at i-w. R exits at i.
    w = 2*t
    rows, cols, data = {}, {}, []
    for vals in itertools.product(range(2*d),repeat=ell+w):
        # occupied register digit 1..d, empty 0
        r = [0]+[v%d+1 if v>=d else 0 for v in vals]
        l = [0]+[v+1 if v<d else 0 for v in vals]
        a = tuple(r[1:ell+1]+l[w+1:w+ell+1])
        b = tuple(r[ell+1:]+l[1:w+1])
        val = np.sqrt(np.prod([x if v>=d else 1-x for x,v in zip(p,vals)])/d**len(p))
        phase = 0
        # Explicit forward ticks in the incoming coordinates, including interior gates
        for k in range(t):
            for i in range(1,len(r)):
                if not r[i]:
                    continue
                for j in (i+2*k+1,i+2*k+2):
                    if j<len(l) and l[j]:
                        phase += (r[i]-1)*(l[j]-1)
        val *= (-1)**phase
        data.append((rows.setdefault(a,len(rows)),cols.setdefault(b,len(cols)),val))
    M = np.zeros((len(rows),len(cols)))
    for i,j,val in data:
        M[i,j] += val
    q = np.array([np.count_nonzero(a) for a in rows])
    rho = M @ M.T
    assert np.allclose(rho[q[:,None]!=q[None,:]],0)
    spectrum = []
    for charge in set(q):
        v = np.linalg.eigvalsh(rho[np.ix_(q==charge,q==charge)])
        spectrum.extend((charge,e) for e in v if e>1.e-12)
    return spectrum

def transfer(p,n,z,rev):
    h = d**(1-n)
    mat = None
    for x in p:
        weights = np.array([(1-x)**n,x**n],dtype=complex)*([z,1] if rev else [1,z])
        if mat is None:
            mat = np.diag(weights)
        else:
            mat = mat @ (np.array([[1,1],[h,1]])*weights)
    return mat

def predict(ell,t,p,n,z):
    m = min(ell,2*t)
    if not m:
        return z**ell
    u = transfer(p[:m],n,z,False).sum(axis=0)
    v = transfer(p[-m:],n,z,True).sum(axis=1)
    G = p[m:-m] if ell<2*t else []
    val = 0
    point,unif = np.eye(d)[0],np.ones(d)/d
    for a,b in itertools.product([0,1],repeat=2):
        E = 1
        if len(G):
            A,B = np.prod(1-G),np.prod(G)
            f,g = (unif if a else point),(unif if not b else point)
            law = A*np.outer(f,point)+B*np.outer(point,g)+(1-A-B)*np.outer(f,g)
            E = (law**n).sum()
        val += u[a]*v[b]*E
    return z**(ell-m)*val

for ell,t in [(3,0),(1,1),(2,1),(3,1),(1,2),(2,2)]:
    p = np.linspace(.16,.73,ell+2*t)
    spec = direct(ell,t,p)
    err = max(abs(sum(e**n*z**q for q,e in spec)-predict(ell,t,p,n,z))
              for n in (1.,1.4,2.,3.) for z in (1,np.exp(.71j),np.exp(2.3j)))
    print("length",ell,"ticks",t,"nonzero eigenvalues",len(spec),"agreement",err<1e-11)
    assert err<1e-11

p=.3
n=2.
h=d**(1-n)
a,b=(1-p)**n,p**n
lam=.5*(a+b+np.sqrt((a-b)**2+4*a*b*h))
for m in [100,200,300]:
    M=transfer([p]*m,n,1.,False).real.sum()
    N=transfer([p]*(m+1),n,1.,False).real.sum()
    assert abs(N/M-lam)<1e-12
print("Homogeneous one-pair growth factor",round(lam,10))
