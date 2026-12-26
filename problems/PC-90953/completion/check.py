"""Check the commutator and projected identities on symbolic test data."""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import sympy as s


def check(d,m):
    t,a,beta,alpha=s.symbols("t a beta alpha",positive=True)
    x,v=s.symbols(f"x:{d}"),s.symbols(f"v:{d}")
    f=s.Function("f")(t,*x,*v)
    U=s.Function("U")(*x)
    bias=s.Function("G")(t,*x[:m])
    B=[-(U+bias).diff(z) for z in x]

    def T(g):
        return g.diff(t)+sum(v[i]*g.diff(x[i])+B[i]*g.diff(v[i])
                         -(v[i]*g).diff(v[i])-g.diff(v[i],2)/beta for i in range(d))

    for j in range(d):
        def Z(g):
            return (t-a)*(g.diff(x[j])+beta*U.diff(x[j])*g)+g.diff(v[j])+beta*v[j]*g
        R=[f.diff(z)+beta*z*f for z in v]
        expected=-R[j]+(t-a)*sum(U.diff(x[i],x[j])*R[i] for i in range(d))
        error=s.expand(T(Z(f))-Z(T(f))-expected)
        if j>=m:
            assert error==0
        else:
            # A collective derivative would introduce the singular terms.
            assert error!=0 and error.has(bias)
    print("dimension",d,"collective",m,"fibre identity and negative control passed")

    y=x[:m]
    r=s.Function("r")(t,*y)
    j=[s.Function("j"+str(i))(t,*y) for i in range(m)]
    g=[s.Function("g"+str(i))(t,*y) for i in range(m)]
    E=s.Matrix(m,m,lambda i,l:s.Function(f"E{min(i,l)}{max(i,l)}")(t,*y))
    c=(1+alpha)/beta
    mom=E+c*r*s.eye(m)
    continuity=r.diff(t)+sum(j[i].diff(y[i]) for i in range(m))
    momentum=[j[i].diff(t)+sum(mom[i,l].diff(y[l]) for l in range(m))+j[i]+g[i]
              for i in range(m)]
    comb=continuity.diff(t)+sum(momentum[i].diff(y[i]) for i in range(m))
    lhs=r.diff(t,2)+c*sum(r.diff(z,2) for z in y)
    rhs=-sum(2*j[i].diff(t,y[i])+(j[i]+g[i]).diff(y[i]) for i in range(m))
    rhs-=sum(E[i,l].diff(y[i],y[l]) for i in range(m) for l in range(m))
    assert s.expand(comb-lhs+rhs)==0

    row=s.Matrix(j)
    C=s.Matrix(m,m,lambda i,l:s.symbols(f"C{min(i,l)}{max(i,l)}"))
    G=C+alpha*r*s.eye(m)/beta
    mat=s.Matrix.vstack(s.Matrix.hstack(s.Matrix([[r]]),row.T),
                        s.Matrix.hstack(row,G+row*row.T/r))
    assert s.expand(mat.det()-r*G.det())==0
    print("elliptic projection and determinant identities passed")


for pair in [(2,1),(3,2)]:
    check(*pair)
