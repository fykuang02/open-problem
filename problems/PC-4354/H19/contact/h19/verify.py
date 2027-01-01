"""PC-4354 H19. Exact checks on the 6x6 witnesses and the charge comparison.
Only Python's standard library is needed. No decision uses float arithmetic.
"""
from fractions import Fraction as Q
from pathlib import Path
import struct,gzip,math,hashlib

N=96
P=10**5
S=10**8
R=10**18
PAR=(-200494,153042,14208,48637,-96717,450,24349,27793,27544)
def require(cond,reason):
    if not cond:raise ArithmeticError(reason)
def interval_pi():
    def a(x,n):
        return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
    u,v=Q(1,5),Q(1,239)
    t=u
    for i in range(2):
        require(0<t<1,'angles')
        t=2*t/(1-t*t)
    require(0<v<1<t and (t-v)/(1+v*t)==1,'Machin')
    lo=16*a(u,18)-4*a(v,7)
    hi=16*a(u,19)-4*a(v,6)
    q=Q(31415926535897932384626433,10**25)
    require(3<q<lo<hi<q+Q(1,10**25)<Q(22,7),'pi interval')
    return q
def grid():
    pi=interval_pi()
    require(Q(7**53,math.factorial(53))<Q(1,10**23),'trig error')
    a={i:(N-1)**2-i*i for i in range(-N+2,N-1)}
    b=[sum(v*a.get(i+d,0) for i,v in a.items()) for d in range(3)]
    require(all(0<x<=b[0]<2*x for x in b),'deconvolution')
    # sin and cos, both evaluated through degree 52.
    def cs(k,d):
        u=pi*k*d/N
        w=Q(b[0],b[d])
        r=[0,0]
        term=w*R
        for j in range(53):
            r[j%2]+=term*(-1)**(j//2)
            term*=u/(j+1)
        return [int(x.__floor__()) for x in r]
    result=[cs(i,1)+cs(i,2) for i in range(N+1)]
    require(all(abs(t)<=2*R for row in result for t in row),'grid range')
    return result

def matrix(x,y):
    # All entries multiplied by 8 * R^2 * P before final flooring.
    l,b,h,r,s,t,w,f,g=PAR
    out=[[0]*6 for i in range(6)]
    e=-4*(x[0]+y[0])
    out[0][0]=(8*P-w)*e*R-8*l*R**2
    out[1][1]=(8*P+8*s+4*t)*e*R+8*(-l+8*P+w)*R**2
    out[0][1]=(8*P+4*s)*e*R+8*b*R**2
    for j,(c,d,m,a),other in [(2,x,y[0]),(4,y,x[0])]:
        for k,u in enumerate([r,s]):
            out[k][j]=(-16*h+(2-6*k)*w)*R**2+(16*u*c-8*f*m)*R-16*g*c*other
            out[k][j+1]=(16*u*d-8*f*a)*R-16*g*d*other
        out[j][j]=(32*h*R+16*t*c+16*f*m)*R
        out[j+1][j+1]=(32*h*R-16*t*c-16*f*m)*R
        out[j][j+1]=(16*t*d+16*f*a)*R
    for i in range(2):
        for j in range(2):out[i+2][j+4]=32*g*x[i]*y[j]
    return [[out[min(i,j)][max(i,j)]*S//(8*R**2*P) for j in range(6)] for i in range(6)]

def positive(M):
    # Fraction-free symmetric elimination. The successive pivots are
    # the leading principal minors. All divisions are checked.
    previous=1
    for k in range(6):
        pivot=M[k][k]
        require(pivot>0,'positive definiteness')
        for i in range(k+1,6):
            for j in range(i,6):
                v,r=divmod(pivot*M[i][j]-M[k][i]*M[k][j],previous)
                require(r==0,'Bareiss divisibility')
                M[i][j]=v
        previous=pivot

def trace(Y):
    # Coefficients against 1,p,R_1,R_2,R_diagonal, multiplied by two.
    u=Y[0][2]+Y[0][4]
    v=Y[1][2]+Y[1][4]
    a=Y[2][2]+Y[4][4]
    b=Y[3][3]+Y[5][5]
    return (2*Y[0][0],-2*Y[0][0]+2*Y[1][1]+4*u+a+b,-4*u+4*v,a-b,4*Y[2][4])
def read():
    mesh=grid()
    raw=gzip.decompress(Path(__file__).with_name('cones.gz').read_bytes())
    count=(N+1)*(N+2)//2
    require(len(raw)==count*84,'matrix count')
    print('Payload SHA256',hashlib.sha256(raw).hexdigest())
    triangles=struct.iter_unpack('<21i',raw)
    co=[0]*5
    mass=0
    for i in range(N+1):
        for j in range(i+1):
            z=iter(next(triangles))
            Y=[[0]*6 for _ in range(6)]
            for r in range(6):
                for k in range(r,6):Y[r][k]=Y[k][r]=next(z)
            K=matrix(mesh[i],mesh[j])
            B=[[Y[r][k]+K[r][k]-7*(r==k) for k in range(6)] for r in range(6)]
            mass_ij=(1 if i in (0,N) else 2)*(1 if j in (0,N) else 2)*(1 if i==j else 2)
            mass+=mass_ij
            for k,val in enumerate(trace(Y)):co[k]+=val*mass_ij
            positive(Y);positive(B)
    require(mass==4*N*N,'grid multiplicities')
    print('Verified',count,'pairs of positive matrices. Total weight',mass)
    c,k,t,u,v=[Q(z,2*mass*S) for z in co]
    l,w=Q(PAR[0],P),Q(PAR[6],P)
    require(w>0,'local sign')
    t,u,v=w-t,-u,-v
    slope=(l-w-k+min(0,t)+min(0,u)+min(0,v))/2
    print('Affine lower bound e(x) >=',-c,'+',slope,'* x')
    print('Residual coefficients',t,u,v)
    return -c,slope

def compare(L,m):
    pi=interval_pi()
    rho=Q(7,8)
    U=-Q(731892,10**6)
    m0=Q(1041466727786596844,576460752303423488)
    B=-Q(813065,10**6)
    # Basic upper bound for the slope excluding contacts beyond one.
    require(B<U and -Q(2,5)-B <4*(1-rho),'upper field')
    require(m<0 and L+m*rho<U,'line shape')
    # Every possible upper endpoint y lies in one of the following intervals.
    t=Q('0.22428')
    a=rho+Q('0.11213')
    require(2*(a-rho)<t,'short upper side')
    best=0
    for s in ['0.998','0.9998','0.99998','0.999998','0.9999998','1']:
        b=Q(s)
        require(rho<a<b<=1,'cover')
        mu=m0+(B-U)/(a-rho)
        require(mu>0,'supporting slope')
        x=(L-U+mu*rho)/(mu-m)
        require(0<x<rho,'contact bound')
        z=pi*(b-rho)/(b-x)
        require(0<z and Q(22,7)*(b-rho)<b-x,'small angle')
        cap=2*(b-rho)*sum((-1)**i*z**(2*i)/math.factorial(2*i+1) for i in range(7))
        print('y in',a,b,'x >=',x,'amplitude <=',Q(math.ceil(cap*10**10),10**10))
        best=max(best,cap)
        a=b
    require(a==1 and best<t,'target')
    print('PASS amplitude < 0.22428')
    m1=(U-L)/rho
    m2=m0-(U-B)/(1-rho)
    require(m<m1<m2<m0 and U-L-m*rho>0,'variance intervals')
    def cap(mu):return (U-L-m*rho)*(U-B)/((mu-m)*(m0-mu))
    W=max(map(cap,(m1,m2)))
    require(W<Q('.04586253'),'collective cap')
    print('Collective charge mass at most',W,'< 0.04586253')

if __name__=='__main__':compare(*read())
