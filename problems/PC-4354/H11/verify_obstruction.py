"""Feasible rational point for a relaxation only. See LIMIT.md."""
from fractions import Fraction as Q
from pathlib import Path
import runpy
m=runpy.run_path(str(Path(__file__).with_name("verify_joint.py")))
A,mu=m["A"],m["mu"]
inv,mat,mm,check=[m[k] for k in ("inv","matrix","product","require")]
I=range(8)

def verify():
    rows=[[318,234,124,-28,-92,-38,49,53],
          [234,479,257,40,-83,-54,35,49],
          [124,257,363,209,101,0,-54,-38],
          [-28,40,209,425,292,101,-83,-92]]
    P=[[Q(v,1000) for v in row] for row in rows+[row[::-1] for row in rows[::-1]]]
    inv(P)
    inv(mat(lambda i,j:Q(i==j)-P[i][j]))
    P2=mm(P,P)
    D=mat(lambda i,j:P[i][j]-P2[i][j])
    p=[P[i][i] for i in I]
    q=[z*(1-z) for z in p]
    h=[Q(50 if i in (0,7) else 85,100) for i in I]
    v=[Q(234 if i in (0,7) else 160,1000) for i in I]
    s=[D[i][i] for i in I]
    loss=[]
    for i in I:
        double=p[i]*p[i]-h[i]/8
        check(max(0,2*p[i]-1)<=double<=p[i],"site probabilities")
        extra=0
        if i in (0,7):
            check(v[i]==P[i][1 if i==0 else 6],"reflection")
            check(2*s[i]>=q[i]+h[i]**2/(64*q[i]),"corner")
            extra=q[i]-s[i]-v[i]**2
            check(extra>=0,"remaining correlations")
        loss.append(h[i]**2/(64*q[i])+v[i]**2+extra)
    inv(mat(lambda i,j:D[i][j]-(i==j)*loss[i]))
    # The two cut bounds with zero presumed surplus.
    path=4*sum(P[i][i+1] for i in range(7))
    delta=sum(8*p[i]**2-2*mu*p[i]-h[i]-4*v[i] for i in I)-path
    col=8*A+7*mu+delta
    ring=col-(A+7*mu/8)-8*p[0]**2+2*mu*p[0]+h[0]+8*v[0]
    check(max(col,ring)<0,"edge cuts")
    # Single-edge energy matrix for arbitrary real site weights.
    def cost(i,j):
        if i!=j:
            return -P[i][j] if abs(i-j)==1 else Q(0)
        return h[i]+v[i]+sum(P[i][k] for k in I if abs(k-i)==1)
    K=mat(cost)
    Ki=inv(K)
    cap=sum(s[i]*Ki[i][j]*s[j] for i in I for j in I)/8
    check(cap<Q(128,10000)<A-Q(4,5),"fails to certify -0.80")
    print("PASS edge-relaxation example. Slacks in millionths",
          (-10**6*col)//1, (-10**6*ring)//1)
    print("PASS ceil(1e9 gain cap)",-((-10**9*cap)//1),
          "required",10**9*(A-Q(4,5)))
    # Genuine grand ground states must also pass the two omitted local tests.
    c, j = 0, 1
    dc = p[c]**2-h[c]/8
    dj = p[j]**2-h[j]/8
    moment = 2*(P[c][1]+v[c])-8*dc-mu*(1-2*p[c])
    violation = (8-mu)**2*dj-4*3*(p[j]-dj)
    check(0 < mu < 8 and dj > 0, "elimination hypotheses")
    check(moment < 0 and violation > 0, "exclusion by further ground tests")
    print("PASS omitted local tests violated, floors in millionths",
          (-10**6*moment)//1, (10**6*violation)//1)
    print("Only a point of the relaxed inequalities. No Hubbard state is asserted.")

if __name__=="__main__":
    verify()
