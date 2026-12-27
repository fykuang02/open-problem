"""Rigorous integer brackets for the Laplace crossover, plus consistency tests."""
from math import gamma, sqrt, pi, sin, cos, exp

S = 10**36

def up(a,b):
    return -(-a//b)

def arc(D,i):
    # atan((i+1)/D)-atan(i/D)=atan(D/(D^2+i(i+1))).
    z = D*D+i*(i+1)
    # truncating the alternating arctangent series
    t = S*D
    lower = t//z - up(S*D**3,3*z**3)
    upper = up(t,z) - S*D**3//(3*z**3) + up(S*D**5,5*z**5)
    return lower,upper

def rho(D,i,a):
    # a = 4q^2 or -1 (quartic control), -2 (flat control)
    if a == -2:
        return S//D,up(S,D)
    p = (3*i*i+3*i+1)*S
    den = 3*D**3
    if a == -1:
        return p//den,up(p,den)
    p += (1-a)*3*D**2*S
    lo,hi=arc(D,i)
    return max(0,p//den+a*lo),up(p,den)+a*hi

def bound(a,D=2048,X=12):
    # scaled by S. Left endpoint charges, Dirichlet at X for upper.
    # Right endpoint charges, Neumann at X for lower.
    lo=0
    hi=None
    assert S % D == 0
    h=S//D
    for i in reversed(range(D*X)):
        l,u=rho(D,i,a)
        assert 0<=l<=u
        b=lo+h
        lo=S*S*b//(S*S+u*b)
        if hi is None:
            assert l>0
            hi=h+up(S*S,l)
        else:
            hi=h+up(S*S*hi,S*S+l*hi)
    assert 0<lo<=hi
    return 100000*S//hi,up(100000*S,lo)

def show(n):
    return f"{n//100000}.{n%100000:05d}"

if __name__=="__main__":
    bracket=[]
    for a in [-2,-1,0,1,4]:
        l,h=bound(a)
        print(f"a={a:2d}  [{show(l)}, {show(h)}]")
        if a==-2:
            assert l<=100000<=h
        elif a==-1:
            assert l<=2*gamma(.75)/gamma(.25)*100000<=h
        else:
            bracket.append((l,h))
    assert all(left[0]>right[1] for left,right in zip(bracket,bracket[1:]))
    print("Monotone order of all three sample crossover integrals certified")
    print("Limiting power-law amplitudes (decimal checks):", f"{1/sqrt(pi):.9f}", f"{2/gamma(.25):.9f}")
    # Time-averaged response to unit sinusoidal forcing.
    # 2 cos(Delta u) <sin(omega t) sin(omega(t-u))> equals
    # cos(Delta u) cos(omega u), integrated against exp(-gamma u).
    for g,d,w in [(1.4,2.1,1.0),(.8,3,3),(2.0,0.5,6.5)]:
        N=50000
        step=40/g/N
        def kernel(i):
            u=step*i
            return exp(-g*u)*cos(w*u)*cos(d*u)
        approx=step/3*(kernel(0)+kernel(N)+sum((4 if i%2 else 2)*kernel(i) for i in range(1,N)))
        target=g/2*(1/(g*g+(d-w)**2)+1/(g*g+(d+w)**2))
        assert abs(approx-target)<1.e-10
    print("Three broadening-kernel checks passed")

# Additional numerical test of the onset normalization. Two-level toy,
# Fourier harmonics -6,...,6, not a truncation estimate for the gas.
def resolvent_test(omega):
    damping,g=0.8,3.0
    period=16*(omega**2+damping**2)/(g*g*damping)
    labels=[(n,m,k) for k in range(-6,7) for n in range(2) for m in range(2)]
    ix={u:i for i,u in enumerate(labels)}
    nvar=len(labels)
    H=[[0j]*(nvar+1) for _ in labels]
    drive=[[0.5,1/sqrt(8)],[1/sqrt(8),0.5]]
    for row,(n,m,k) in zip(H,labels):
        row[ix[n,m,k]]=1/period+damping*(m!=n)-1j*(k*omega+n-m)
        row[-1]=int(n==m==k==0)
        for l in [k-1,k+1]:
            if abs(l)>6:
                continue
            for j in range(2):
                row[ix[j,m,l]]-=1j*g/2*drive[n][j]
                row[ix[n,j,l]]+=1j*g/2*drive[j][m]
    for i in range(nvar):
        j=max(range(i,nvar),key=lambda j:abs(H[j][i]))
        H[i],H[j]=H[j],H[i]
        inv=1/H[i][i]
        H[i]=[x*inv for x in H[i]]
        for j in range(nvar):
            if i==j or H[j][i]==0:
                continue
            ratio=H[j][i]
            H[j]=[v-ratio*y for v,y in zip(H[j],H[i])]
    X=[r[-1] for r in H]
    G=X[ix[0,0,0]]
    form=sum(abs(x)**2*(1/period+damping*(n!=m)) for x,(n,m,k) in zip(X,labels))
    assert abs(form-G)<1.e-9*period
    return G.real/period

if __name__=="__main__":
    for w in (50,500,5000):
        value=resolvent_test(w)
        print("Toy averaged transform at omega =",w,":",f"{value:.8f}")
    # Coupling 16*(1/sqrt(8))^2=2, so (1+(1+4)^(-1))/2
    assert abs(value-0.6)<1.e-5
