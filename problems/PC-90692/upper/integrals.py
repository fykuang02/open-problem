"""Check J* and the eight deficit constants against rational Green enclosures."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from green import T,key,R,require,root
from spectral import orbit,read
from local import weights,swidth,J
from collections import Counter
from math import lcm
origin=(0,0,0)
class Poly(dict):
    def __add__(self,x):
        y=Poly(self)
        for v,c in aspoly(x).items():y[v]=y.get(v,0)+c
        return y
    __radd__=__add__
    def __mul__(self,x):
        y=Poly()
        for i,c in self.items():
            for j,d in aspoly(x).items():
                k=tuple(a+b for a,b in zip(i,j))
                y[k]=y.get(k,0)+c*d
        return y
    __rmul__=__mul__
def aspoly(x):return x if isinstance(x,Poly)else Poly({origin:x})
def deficit():
    # Under a cubic integral, the three relative positions of one axis
    # give eta=0, x_b and x_b+x_c with weight one each.
    def X(i):
        u=tuple(int(i==k)for k in range(3))
        return Poly({origin:R(1),u:R(-1,2),tuple(-x for x in u):R(-1,2)})
    t,p,q=map(X,range(3))
    z={k:Counter()for k in weights}
    for e in (Poly(),p,p+q):
        h=4+(-2)*e
        a=R(4361,10000)+R(-29,80)*e+R(17,250)*e*e
        g=R(309,2500)+R(1133,5000)*e
        f=(2+(-1)*t)*a*a
        N=2*a+2*f*g
        B=(-1)*f*g*g
        V=(-1)*a*a
        funcs={'n0':N,'n1':h*N,'b0':B,'b1':h*B,'v0':V,'v1':h*V,'d':V,'e':-2*a*e}
        for k,x in funcs.items():
            for i,c in (t*x).items():z[k][key(i)]+=c
    require(all(sum(row.values())==0 for row in z.values()))
    return z
def flatten(table):
    d=lcm(*(x.denominator for x in table.values()))
    return {k:x.numerator*(d//x.denominator)for k,x in table.items()if x},d
def enclosure(v,c,a,b):
    x,y=c*a,c*b
    v[0]+=min(x,y);v[1]+=max(x,y)
def potentials(g):
    D={}
    n=max(map(sum,g))+1
    edge={(i,j,n-i-j) for i in range(n+1) for j in range(i+1) if 0<=n-i-j<=j}
    for y in sorted(set(g)|edge,key=sum):
        n=sum(y)
        a,b=g[origin]
        if y[0]>=2:
            x=(y[0]-1,*y[1:])
            l,u=g[key(x)]
            A,B=D[key((y[0]-2,*y[1:]))]
            D[y]=A+12*x[0]*l,B+12*x[0]*u
        elif n==3:
            l,u=g[1,1,0]
            D[y]=5*a-6*u,5*b-6*l
        elif n==2:D[y]=3*a,3*b
        elif n==1:D[y]=2*a,2*b
        else:D[y]=0,0
    return D
def certify(p,chi,g):
    P,d=flatten(p)
    j=[0,0]
    for v,c in P.items():enclosure(j,c,*g[v])
    x,y=[chi+R(t,d*T)for t in j]
    print('J enclosure x 10^23',x*10**23//1,-((-y*10**23)//1),flush=True)
    require(y<=J<=x+R(1,10**15))
    H=potentials(g)
    z=deficit()
    func={}
    for k in set().union(*(row.keys()for row in z.values())):
        shifts=orbit(k)
        h=[0,0]
        for (i,j,l),c in P.items():
            a=b=0
            for x,y,t in shifts:
                u,v=H[key((x+i,y+j,t+l))]
                a+=u;b+=v
            enclosure(h,-c,a,b)
        func[k]=[R(t,3*T*d*len(shifts))for t in h]
    for name,row in z.items():
        h=[0,0]
        for k,c in row.items():enclosure(h,c,*func[k])
        a,b=h
        print(name,'x 10^23',a*10**23//1,-((-b*10**23)//1),flush=True)
        require(weights[name]-swidth<=a<=b<=weights[name]+swidth)
if __name__=='__main__':
    G={tuple(k):v for k,v in json.loads((root/'green.json').read_text())}
    certify(*read(),G)
