"""Integer verifier for H15 Nambu bounds. NumPy only proposes candidates."""
from fractions import Fraction as Q
from math import isqrt

N = 256
S = 10**12
U = 10**8
G = 10**6
LIMITS = [44501,39580,39435,28276,24087,23971]
# E cap, s, mu, b, B00, B01, B11, seed d. All in millionths.
ROWS = [
 (-500000,2733385,710647,933855,0,0,0,0),
 (-658714,1905868,701230,890420,0,0,0,0),
 (-662600,1886700,700620,889450,0,0,0,0),
 (-500000,3004179,678483,783870,-25720,-84154,-112225,13250),
 (-658714,2383752,622923,781887,-104508,-85543,-138350,9219),
 (-662600,2368900,621490,781910,-106060,-85554,-138880,9130),
]

def check(ok,what):
    if not ok: raise ArithmeticError(what)

def nodes(n=N):
    # Dyadic half-angle intervals for cos(pi*j/n) in units 1/S.
    check(n>=8 and n&(n-1)==0,'power of two')
    g=[(S,S),(0,0),(-S,-S)]
    while len(g)<n+1:
        ht=[(isqrt(S*(S+l)//2), min(S,isqrt(S*(S+r)//2)+1)) for l,r in g[:-1]]
        g=ht+[(0,0)]+[(-r,-l) for l,r in reversed(ht)]
    check(len(g)==n+1 and all(-S<=l<=r<=S and r-l<=100 for l,r in g),'grid')
    w=[1]+[2]*(n-1)+[1]
    return [((l+r)//2*4*n*n,wt) for (l,r),wt in zip(g,w)], S*(4*n*n-5)

def mat(x,y,F,row):
    # Upper triangle, in units 1/U, truncating separate rational functions downward.
    _,s,m,b,a,c,d,seed=row
    z=y if seed==0 else -y
    e=U*(-10*(x+y)*F+4*x*y)//(5*F*F)
    t=U*(-10*(x+z)*F+4*x*z)//(5*F*F)
    v=U*s*(x-(y if seed==0 else 0))//(F*G)
    h=U//G
    return (e-m*h,e+b*h,v+a*h,v+c*h,e+4*U-m*h,v+c*h,v+d*h,
            -t+m*h,-t-b*h,-t-4*U+m*h)

def pos(A):
    # Fraction-free first pivot followed by the 3x3 Sylvester test.
    a,b,c,d,e,f,g,h,i,j=A
    l,r,s=a*e-b*b,a*f-b*c,a*g-b*d
    u,v,w=a*h-c*c,a*i-c*d,a*j-d*d
    return (a>0 and l>0 and l*u>r*r and
            (l*u-r*r)*w - l*v*v - s*s*u + 2*r*s*v >0)

def propose(K,weights,row):
    import numpy as np
    # No trust in numerical eigensolvers, Cholesky, or rounding.
    x=np.asarray(K,dtype=float)
    ii,jj=np.triu_indices(4)
    mats=np.zeros((len(x),4,4))
    mats[:,ii,jj]=mats[:,jj,ii]=x/U
    d=row[-1]/G
    weights=np.array(weights)/sum(weights)
    R=np.diag([9/16,7/16,9/16,7/16])
    def candidate(d):
        H=R.copy()
        H[0,3]=H[3,0]=d
        H[1,2]=H[2,1]=-d
        C=np.linalg.cholesky(H)
        vals,V=np.linalg.eigh(C.T@mats@C)
        neg=(V*np.maximum(-vals,0.)[:,None,:])@V.transpose(0,2,1)
        Z=np.linalg.inv(C)
        Y=Z.T@neg@Z
        return Y,row[5]/G-np.dot(weights,Y[:,0,3]-Y[:,1,2])
    Y,diff=candidate(d)
    if row[-1]!=0:
        for _ in range(6):
            d-=diff/2.
            Y,diff=candidate(d)
    Y=Y[:,ii,jj]
    Y[:,[0,4,7,9]]+=16/U
    return np.rint(Y*U).astype(np.int64).tolist()

def certificate(row,width=0,swap=False,witness=propose):
    E,s,m,b,a,c,d,seed=row
    check(U%G==0 and 0<s<4*G,'scales')
    g,F=nodes()
    if width:
        check(width>=4 and (2*N)%width==0 and width%2==0,'transverse width')
        # Transverse cosine uses an unexpanded node. Undo the radial expansion.
        t=[(x//(4*N*N)*(4*N*N-5),w) for x,w in g[::(2*N//width)]]
    else:
        t=g
    K=[mat(y,x,F,row) if swap else mat(x,y,F,row) for x,_ in g for y,_ in t]
    weights=[i*j for _,i in g for _,j in t]
    W=sum(weights)
    check(W==2*N*(width or 2*N),'quadrature masses')
    Y=witness(K,weights,row)
    check(len(Y)==len(K),'array dimension')
    cap=cross=0
    for w,y,k in zip(weights,Y,K):
        check(len(y)==10 and all(type(r)==int for r in y),'integer witness')
        check(pos(y),'first cone')
        check(pos(tuple(z+t-g for z,t,g in zip(y,k,(8,0,0,0,8,0,0,8,0,8)))),'second cone')
        cap+=w*(9*(y[0]+y[7])+7*(y[4]+y[9]))
        cross+=w*(y[3]-y[5])
    constant=Q(cap,16*U*W)+abs(Q(c,G)-Q(cross,U*W))-Q(7,4)+Q(m,8*G)
    return constant

def verify(row,limit):
    E,s,m,b,a,c,d,seed=row
    ratio=(Q(E,G)+certificate(row))/Q(s,G)
    check(ratio>0,'ratio')
    check(ratio**2<2*Q(limit,10**5)**2,'final inequality')
    print('PASS',('00' if seed==0 else '0pi'),'E cap',E,'in millionths, amplitude below',limit,'in 1e-5 units',flush=True)

if __name__=='__main__':
    check(len(ROWS)==len(LIMITS)==6,'number of rows')
    for row,limit in zip(ROWS,LIMITS):verify(row,limit)
