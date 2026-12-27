"""Exact checks for WEIGHTED.md. Standard library, Python 3.10+."""
from fractions import Fraction as Q
import json
from pathlib import Path
import runpy

ROOT=Path(__file__).resolve().parent
joint=runpy.run_path(str(ROOT/'verify_joint.py'))
matrix,inv,product,require=[joint[k] for k in ('matrix','inv','product','require')]
I=range(8)
A,mu=joint["A"],joint["mu"]
d=17
m=[int(i in (0,7)) for i in I]
r=[1+Q(c,2) for c in m]
h=[Q(c,4) for c in m]

def read(filename):
    data=json.loads((ROOT/filename).read_bytes())
    den=data["scale"]
    require(den in (10**7,10**9) and type(den)==int,"denominator")
    def unpack(row,n):
        require(len(row)==n and all(type(i)==int for i in row),"integer entries")
        return [Q(x,den) for x in row]
    def mat(key):
        rows=[unpack(row,8) for row in data[key]]
        require(len(rows)==4,"reflected rows")
        M=rows+[row[::-1] for row in rows[::-1]]
        require(M==matrix(lambda i,j:M[j][i]),"symmetry")
        return M
    l,b,w,*alpha=unpack(data["params"],7)
    require(l>0 and b>0,"inequality direction")
    return l,b,w,alpha+alpha[::-1],mat("G"),mat("Y")

def cycles(n):
    # Each oriented edge is fixed, so neither rotations nor reflections
    # are factored out. The last step back to the source is forced.
    used={(0,0),(1,0)}
    def visit(i,j):
        if len(used)==n:
            return int(abs(i)+abs(j)==1)
        count=0
        for x,y in ((i-1,j),(i+1,j),(i,j-1),(i,j+1)):
            if (x,y) not in used:
                used.add((x,y))
                count+=visit(x,y)
                used.remove((x,y))
        return count
    return visit(1,0)

def prob():
    c=[cycles(n) for n in (4,6,8)]
    require(c==[2,6,28],"short simple cycles")
    for i in I:
        for j in I:
            require((r[i]-r[j])**2<=h[i]+h[j],"weight loss")
    u=sum(x*x for x in r)/d**2
    require(u==Q(21,578) and 9*u<1,"activity")
    # ((1+12x)(1-bad)-(1+7x+9x^2))/x is decreasing.
    delta=5-9*u-(1+12*u)*(c[0]+c[1]*u+c[2]*u**2+9**4*u**3/(1-9*u))
    require(delta>0,"matching insertion")
    print("PASS cycles",*c,"max activity",u,"floor(1e9 rate slack)",(10**9*delta)//1)
    return u

def certify(filename,t,strength,u):
    l,b,w,alpha,G,Y=read(filename)
    require(0<=strength<=1, 'mixing')
    weights=[1-strength*c/2 for c in m]
    inward=[1-strength*c for c in m]
    penalty=32*12*t
    k=[2*d*r[i]-penalty*(r[i]**2-h[i]) for i in I]
    def entry(i,j):
        if i==j: return -alpha[i]
        if abs(i-j)!=1: return Q(0)
        return l+((r[i]-r[j])**2+w*(m[i]+m[j]))/4
    M=matrix(entry)
    inv(G)
    GY=product(G,Y)
    R=matrix(lambda i,j:M[i][j]+G[i][j]-GY[i][j]-GY[j][i])
    residual=sum(abs(x) for row in R for x in row)
    F=2*(sum(GY[i][j]*Y[j][i] for i in I for j in I)+residual)
    T=matrix(lambda i,j:2*G[i][j]+(i==j)*(k[i]-b*m[i]))
    Rinv=inv(T)
    value=l*(8*A+7*mu-32*t-strength*(A+7*mu/8-16*t))-F-8*t*d*d
    for i in I:
        gamma=b*m[i]
        y=Rinv[i][i]
        q=16*(r[i]**2+l*weights[i])**2*y/(1+gamma*y/2)-gamma/2+penalty*h[i]
        v=r[i]**2+4*l*inward[i]-w*m[i]
        lin=2*(l*mu*weights[i]+alpha[i])+q
        square=8*l*weights[i]+q
        require(square>0 and y>0,"square")
        value-=v*v*y/4+lin*lin/(4*square)
    require(value>Q(1,25),"weighted margin")

    side=512
    # First bound the gain per seam, then count seams of the finite array.
    seam=32*t+4*value/(d*d*(1+12*u))
    slack=seam*(side-1)/(32*side)-t
    require(slack>0,"finite array surplus")
    print("PASS weighted positive matrices, ceil(1e9 residual)",-((-10**9*residual)//1))
    print("PASS floor(1e9 weighted margin)",(10**9*value)//1)
    print("PASS",side,"boxes per side, floor(1e9 per-site slack)",(10**9*slack)//1)
    print("PASS strict H11 lower bound",t-A)
    if strength==Q(1,2):
        simple_gain=(32*t+4*Q(1,25)/(d*d*(1+12*u)))*(side-1)/(32*side)
        require(simple_gain-t==Q(33061,8499200000), "simplified surplus")
        print("PASS exact surplus with 1/25",simple_gain-t)
        target=Q(3165,10**6)
        B,P=runpy.run_path(str(ROOT/"verify_second.py"))["count_pairs"](5)
        V=1600
        require(B==40 and P==654 and B==2*5*4 and P==B*(B-1)//2-8*4**2+2 and V==64*25,"degree two")
        def poly(x):
            return ((32*t*(1+12*x)+4*Q(1,25)/d**2)*(B+2*P*x)
                    -V*target*(1+B*x+P*x*x))
        vals=[poly(Q(0)),poly(u)]
        require(vals==[Q(52263,180625),Q(422181,104401250)],"endpoint values")
        require(32*t*12*2*P-V*target*P<0 and min(vals)>0,"degree-two endpoints")
        print("PASS weighted two-transfer truncation",target-A,
              "floor(1e9 minimum surplus)",(10**9*min(vals))//1)

if __name__=="__main__":
    upper=prob()
    certify("weighted.json",Q(4065,10**6),Q(0),upper)
    certify("perimeter.json",Q(4165,10**6),Q(1,2),upper)
