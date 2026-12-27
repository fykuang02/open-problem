"""Rational dual certificate for the H11 boundary inequality and matching trial.

Every check is a comparison of integers or exact fractions. No solver, data
download or floating-point input is used. The H13 functional inequality and
the infinite family of matching identities require the accompanying proof.
"""
from fractions import Fraction as Q

def require(ok, why):
    if not ok:
        raise ArithmeticError(why)

def reflect(rows):
    return [[Q(n,10**6) for n in row] for row in rows+[r[::-1] for r in rows[::-1]]]

G = reflect([
    [2174323,-1232284,269971,202368,99266,-3757,-87445,-29112],
    [-1232284,1676308,-590331,379763,198885,6406,-80961,-87445],
    [269971,-590331,1681369,-672318,248394,123138,6406,-3757],
    [202368,379763,-672318,1550001,-748065,248394,198885,99266]])
Y = reflect([
    [213964,261972,156029,19475,-51591,-36871,8395,20224],
    [261972,473607,290468,86192,-41527,-51844,-1623,8395],
    [156029,290468,343242,221911,105953,8023,-51844,-36871],
    [19475,86192,221911,363003,271462,105953,-41527,-51591]])
mu=Q(1041466727786596844,576460752303423488)
A=Q(162613,200000)
a,lam,alpha=Q(59,2),Q(29,20),Q(103,100)
b0,row,eta=Q(27),Q(9,4),-Q(39,50)
x=Q(7,1000)
I=range(8)

def matrix(f):
    return [[f(i,j) for j in I] for i in I]

def product(A,B):
    return matrix(lambda i,j:sum(A[i][k]*B[k][j] for k in I))

def inv(M):
    # Symmetric Gaussian elimination without row permutations. Positive
    # pivots on a symmetric input certify positive definiteness by LDL^T.
    require(M==matrix(lambda i,j:M[j][i]),"symmetry")
    B=[M[i][:]+[Q(i==j) for j in I] for i in I]
    for i in I:
        d=B[i][i]
        require(d>0,("positive pivot",i))
        B[i]=[z/d for z in B[i]]
        for j in I:
            if j!=i:
                c=B[j][i]
                B[j]=[p-c*q for p,q in zip(B[j],B[i])]
    R=[r[8:] for r in B]
    require(product(M,R)==matrix(lambda i,j:Q(i==j)),"inverse")
    return R

def edge(t,verbose=True):
    corner=[int(i in (0,7)) for i in I]
    b=[b0*c for c in corner]
    J=matrix(lambda i,j:eta*corner[i] if i==j else
             (1+(corner[i]+corner[j])*row/(4*lam) if abs(i-j)==1 else Q(0)))
    inv(G)
    require(Y==matrix(lambda i,j:Y[j][i]),"Y symmetry")
    GY=product(G,Y)
    R=matrix(lambda i,j:J[i][j]-alpha*(i==j)+G[i][j]-GY[i][j]-GY[j][i])
    residual=sum(abs(z) for r in R for z in r)
    tr=sum(GY[i][j]*Y[j][i] for i in I for j in I)
    F=2*(tr+residual)
    T=matrix(lambda i,j:2*lam*G[i][j]+(a-b[i])*(i==j))
    inverse=inv(T)
    require(residual<Q(1,10000) and F<Q(3024,1000),"trace error")
    result=lam*(8*A+7*mu-F-32*t)
    for i in I:
        r=inverse[i][i]
        H=16*(1+lam)**2*r/(1+b[i]*r/2)-b[i]/2
        v=1+4*lam-row*corner[i]
        p1=2*lam*(mu+alpha-J[i][i])+H
        p2=8*lam+H
        require(p2>0 and r>0,"positive square coefficient")
        result-=v*v*r/4+p1*p1/(4*p2)
    if verbose:
        print("PASS two 8x8 positive matrices, exact inverses and residual")
        print("ceil(1e9 residual)",-((-10**9*residual)//1),
              "ceil(1e9 F)",-((-10**9*F)//1))
        print("floor(1e9 K)", (10**9*result)//1)
    return result

def probability(x):
    require(0<x<Q(1,9),"cycle convergence")
    return (1-2*x-81*x*x/(1-9*x))/(1+7*x+9*x*x)

def matched():
    t=Q(3565,10**6)
    K=Q(677,100)
    require(edge(t)>K, "edge K")
    for kind,prob,target in [
        ("induced",1/(1+x)**23,Q(3065,10**6)),
        ("unique",probability(x),t)]:
        require(prob>0 and target<=t,"probability")
        margin=108*x*x*K-(32*target*200/(199*prob)+x*a)**3
        require(margin>0,kind)
        print("PASS",kind,"floor(1e9 probability)",(10**9*prob)//1,
              "floor(1e9 cubic slack)",(10**9*margin)//1,"target",target-A)
    require(t-A==-Q(8095,10000),"last comparison")

if __name__=="__main__":
    matched()
