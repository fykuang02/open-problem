"""Independent check of the H19 six-field samples. Uses no optimizer or other checker."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import isqrt,factorial
import gzip,struct

P=10**5
s=10**8
T=10**23
G=10**60
def test(flag,where):
    if not flag:raise ValueError(where)
def trig_grid():
    d=G//2
    for i in range(5):
        d=isqrt((G+d)*G//2)
    t=isqrt(G*G-d*d)
    test(d>G//2 and 20*t<G and t>G//40,'angle scale')
    # c_k + i s_k for k=0,...,192 from the angle pi/96.
    z=[(G,0)]
    for i in range(192):
        x,y=z[-1]
        z.append(((x*d-y*t)//G,(y*d+x*t)//G))
    test(abs(z[96][0]+G)+abs(z[96][1])<10**8,'half circle')
    A=lambda j:max(95**2-j*j,0)
    B=lambda k:sum(A(i)*A(i+k) for i in range(-95,96))
    m=[]
    for i in range(97):
        m.append([w*T*B(0)//(B(j)*G) for j in [1,2] for w in z[i*j]])
    return m
def original(x,y):
    # Original site-coordinate symbol times 8 P T^2.
    l,b,h,r,q,t,w,f,g=-200494,153042,14208,48637,-96717,450,24349,27793,27544
    re=[[0]*6 for _ in range(6)]
    im=[[0]*6 for _ in range(6)]
    def add(i,j,a,b=0):
        re[i][j]+=a
        im[i][j]+=b
        if i!=j:
            re[j][i]+=a
            im[j][i]-=b
    e=-4*(x[0]+y[0])*T
    for i in [0,1]:add(i,i,8*P*e+8*T*T*(8*i*P-l))
    add(0,1,8*P*e+8*T*T*b)
    add(0,0,-w*e)
    add(1,1,8*w*T*T)
    phases=[(u[0],sgn*u[1],u[2],sgn*u[3]) for u in [x,y] for sgn in [1,-1]]
    for i,(a,c,u,v) in enumerate(phases):
        k=i+2
        add(k,k,16*h*T*T)
        for j,vj in enumerate([r,q]):
            add(j,k,(-8*h+(1-3*j)*w)*T*T+8*vj*a*T,8*vj*c*T)
        add(0,1,-8*q*a*T)
        add(1,1,-8*(2*q+t)*a*T)
        if not i%2:add(k,k+1,8*t*a*T,-8*t*c*T)
        for j,(a1,c1,_,_) in enumerate(phases):
            if i==j:continue
            if i^1==j:rp,ip=u*T,-v*T
            else:rp,ip=a1*a+c1*c,c1*a-a1*c
            v0=f if i^1==j else g
            if i<j:add(k,2+j,8*v0*rp,8*v0*ip)
            for b0 in [0,1]:add(k,b0,-4*v0*rp,-4*v0*ip)
    # Columns of the realifying congruence as (row, power of i).
    cols=[[(0,0)],[(1,0)],[(2,0),(3,0)],[(2,-1),(3,1)],[(4,0),(5,0)],[(4,-1),(5,1)]]
    def gram(u,v):
        a=b=0
        for i,it in u:
            for j,jt in v:
                rp,ip=re[i][j],im[i][j]
                k=(jt-it)%4
                a+=(rp,-ip,-rp,ip)[k]
                b+=(ip,rp,-ip,-rp)[k]
        test(b==0,'real symbol')
        return a
    return [[gram(u,v)*s//(8*P*T*T) for v in cols] for u in cols]

def minors(A):
    # All leading determinants by column subset expansion.
    d={0:1}
    for k in range(6):
        nxt={}
        for mask,val in d.items():
            for j in range(6):
                if mask>>j&1:continue
                b=mask|1<<j
                sign=1-2*((mask>>(j+1)).bit_count()&1)
                nxt[b]=nxt.get(b,0)+val*A[k][j]*sign
        test(nxt[(1<<(k+1))-1]>0,'principal minor')
        d=nxt
def main():
    g=trig_grid()
    raw=gzip.decompress(Path(__file__).with_name('cones.gz').read_bytes())
    test(len(raw)==4753*84,'file size')
    data=iter(struct.iter_unpack('<21i',raw))
    H=[[0]*6 for j in range(6)]
    for i in range(97):
        for j in range(i+1):
            Y=[[0]*6 for j0 in range(6)]
            r=iter(next(data))
            K=original(g[i],g[j])
            m=(1+(0<i<96))*(1+(0<j<96))*(1+(i!=j))
            for a in range(6):
                for b in range(a,6):
                    Y[a][b]=Y[b][a]=next(r)
                    H[a][b]+=m*Y[a][b]
                    H[b][a]=H[a][b]
            minors(Y)
            minors([[Y[a][b]+K[a][b]-7*(a==b) for b in range(6)] for a in range(6)])
    def vertex(p,r,b,d):
        D=[[0]*6 for _ in range(6)]
        D[0][0]=2-2*p;D[1][1]=2*p
        for i in [2,4]:
            D[0][i]=D[i][0]=2*(p-r)
            D[1][i]=D[i][1]=2*r
            D[i][i]=p+b
            D[i+1][i+1]=p-b
        D[2][4]=D[4][2]=2*d
        penalty=sum(D[i][j]*H[i][j] for i in range(6) for j in range(6))
        return F(-200494*p+24349*(r-p),10**5)-F(penalty,2*192**2*10**8)
    α=vertex(0,0,0,0)
    β=(min(vertex(1,i,j,k) for i,j,k in product([0,1],repeat=3))-α)/2
    print('4753 pairs positive. Affine line',α,β)
    test(α==-F(756183842171,921600000000) and β==-F(4875302361023,7372800000000),'line')
    # Independent descending cover, tighter decimal grid near one.
    u=-F('0.731892'); B=-F('0.813065')
    m0=F(1041466727786596844,576460752303423488)
    rho=F(7,8)
    top=0
    # Machin with alternating bounds to twelve decimal digits.
    def arc(q,n):return sum(F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n))
    pi=F('3.14159265358')
    test(16*arc(5,10)-4*arc(239,5)>pi,'pi')
    h=F(1)
    while h>F('.987'):
        a=h-max(F(1,10**7),(1-h)/2)
        mu=m0+(B-u)/(a-rho)
        x=(α-u+mu*rho)/(mu-β)
        z=pi*(h-rho)/(h-x)
        test(0<x<rho<a<=h<=1 and 0<z<1,'cover')
        v=2*(h-rho)*sum((-1)**j*z**(2*j)/factorial(2*j+1) for j in range(5))
        top=max(v,top)
        h=a
    test(top<F('0.22428') and 2*(h-rho)<F('0.22428'),'amplitude')
    print('Independent contact bound below 0.22428. PASS')
    # Alternative parametrization by right width v rather than slope mu.
    v=(u-B)/(m0-(u-α)/rho)
    test(0<v<1-rho and β<(u-α)/rho,'right width')
    def val(y):return y*y*(u-α-β*rho)/((m0-β)*y-(u-B))
    test(val(v)==rho*v and max(val(v),val(1-rho))<F('.04586253'),'collective')
    print('Independent variance check below 0.04586253. PASS')
if __name__=='__main__':main()
