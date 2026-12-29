from fractions import Fraction as F
from itertools import combinations

def antiferro(X,Y,h):
    n=X*Y
    bits=[1<<i for i in range(n)]
    sub=[(-1)**(i%X+i//X) for i in range(n)]
    A=sum(b for i,b in enumerate(bits) if sub[i]==1)
    states=[sum(t) for t in combinations(bits,n//2)]
    idx={z:i for i,z in enumerate(states)}
    edges=[]
    cross=[]
    deg=[0]*n
    for i in range(n):
        x,y=i%X,i//X
        for dx,dy in [(1,0),(0,1)]:
            j=(x+dx)%X+X*((y+dy)%Y)
            if x+dx<X and y+dy<Y:
                edges.append((i,j))
            else:
                cross.append((i,j))
                deg[i]+=1
                deg[j]+=1
    nbr=[]
    bias=[]
    for z in states:
        nbr.append([idx[z^bits[i]^bits[j]] for i,j in edges if bool(z&bits[i])!=bool(z&bits[j])])
        bias.append(sum(deg[i]*sub[i]*(1 if z&bits[i] else -1) for i in range(n)))
    # Integer rounding is used only to generate a trial vector.
    v=[int(z==A) for z in states]
    for k in range(100):
        w=[(10*len(js)+h*bi+100)*u-sum(v[j]*10 for j in js) for u,bi,js in zip(v,bias,nbr)]
        shift=max(0,max(map(abs,w)).bit_length()-85)
        v=[x>>shift for x in w]
    den=sum(x*x for x in v)
    bond=F(sum(u*(sum(v[j] for j in js)-len(js)*u) for u,js in zip(v,nbr)),2*den)
    m=[F(sum(u*u*(1 if z&b else -1) for z,u in zip(states,v)),2*den) for b in bits]
    ext=sum((m[i]*m[j]-F(1,4)) for i,j in cross)
    return (bond+ext)/n
nu=F(47,48)
delta=1-nu
e=antiferro(4,4,4)
# pi < 22/7
x=F(7,22)
trial=e*F(11,12)-(24*x+F(24,5)*x*x)/48
assert trial < -F(1199,1000)
print("half-filled tile density (NN only)",float(e))
print("upper bound using pi < 22/7",float(trial))
L=F(1199,1000)-F(132,10)*delta-nu/2-F(1,50)
assert L>F(414,1000) and L/(2*F(3,4)*nu)>F(282,1000)
print("AF cosine moment and half-zone fraction",float(L),float(L/(2*F(3,4)*nu)))
base=nu+36*delta**2/nu+F(45,1000)
eps=F(4,10000)
assert delta<F(145,1000)**2
penalty=(4+24*F(145,1000))*F(1,50)+16*eps
assert base+penalty<F(1199,1000)
print("spiral bound with eps <= 0.0004",float(base+penalty))
R=(F(1199,1000)-1-F(45,1000))/36
assert R/delta>F(205,1000)
print("max local hole density floor at zero defect",float(R/delta))
