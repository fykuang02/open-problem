"""Integer fixed-point coefficient extraction. See CERTIFICATE.md for the error inequalities."""
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sys

base=Path(__file__).resolve().parent
B=1<<53
D=B**2
EPS=F(1,1<<45)
RND=F(1,10**19)

def require(ok,detail):
    if not ok:raise ArithmeticError(detail)

def vertical(L):
    # Integer surrogates for 2*cos(2*pi*k/L), with absolute error below 3/D.
    require(L in (4,16),"L")
    if L==4:return [2*D,0]
    rt=isqrt(2*D*D)
    a=isqrt(D*(2*D+rt))
    c=isqrt(D*(2*D-rt))
    return [2*D,a,a,rt,rt,c,c,0]

def hop(arr,L,cos):
    hori=-2*sum(arr[i]*arr[(i//L)*L+(i+1)%L] for i in range(2*L))
    vert=-2*sum(arr[i]*arr[i+L] for i in range(L))
    return hori+(vert*cos)//D

def read(path):
    with np.load(path,allow_pickle=False) as data:
        q=data["q"]
    require(q.dtype==np.int64 and q.shape==(8,64,32),"input")
    return q

def generate(q,m):
    """Yield one column at a time, with unnormalized diagonal Gram entries as integers."""
    b=q.shape[0]
    L=2*b
    n=2*L
    req=(b,2*n,n)
    require(q.shape==req,"shape")
    q=q.astype(object)
    for k in range(1,b-1,2):
        require(np.array_equal(q[k],q[k+1]),"unequal standing waves")
    a,h=q[:,:n],q[:,n:]
    aa=a.swapaxes(1,2)@a
    hh=h.swapaxes(1,2)@h
    for j in range(b):
        for i in range(n):
            p=aa[j,i,i]; r=hh[j,i,i]
            err=sum(abs(aa[j,i])+abs(hh[j,i]))-p-r+abs(p+r-D)
            require(err*(1<<45)<=D,("Gram bound",j,i,err/D))
            u=a[j,:,i];v=h[j,:,i]
            yield p,r,hop(u,L,vertical(L)[j]),-hop(v,L,vertical(L)[j]),u,v

def diagonal(q,m):
    """Scaled fixed-point polynomial coefficients, truncating only above the requested degree."""
    b=q.shape[0]; L=2*b; n=2*L
    # Last axis orders a^2, b^2, ab. Use one factor of D throughout.
    w=np.zeros((m+1,3,n),dtype=object)
    z,k,c=np.zeros((3,m+1),dtype=object)
    z[0]=D
    pa=ph=D
    x,y=np.zeros((2,n),dtype=object)
    occ=0
    minsel=2*D
    n_pure=0
    def advance(t):
        out=t*r
        out[1:]+=t[:-1]*p
        return out
    for p,r,ka,kb,a,h in generate(q,m):
        if p>r:
            occ+=1
            pa=pa*p//D
            y+=a*h*D//p
        else:
            ph=ph*r//D
            x+=a*h*D//r
        n_pure+=int(p*r==0)
        minsel=min(minsel,max(p,r))
        coeff=np.stack((a*a,h*h,a*h))
        new=advance(k)+kb*z
        new[1:]+=ka*z[:-1]
        k=new//D
        # c is the pair sum without its extra z or the 1/b from summing the local determinants.
        c=(advance(c)+(w[:,0]@coeff[1])+(w[:,1]@coeff[0])-2*(w[:,2]@coeff[2]))//D
        w=(advance(w)+z[:,None,None]*coeff)//D
        z=advance(z)//D
    norm=F(z[m],D)
    require(norm>0,"zero norm")
    kin=F(k[m],D)
    pair=F(c[m-1],D*b)
    mean=(kin-8*pair+8*m*norm)/(L**2*norm)
    overlap=F(pa*ph,D*D)/norm
    transition=F(sum(x*y),D**2*n*b**2)
    return dict(norm=norm,e=mean,p=overlap,slope=-16*overlap*transition,count=occ,
                minsel=F(minsel,D),pure=n_pure)

def certify(q,m,correct=False):
    t=diagonal(q,m)
    V=(2*q.shape[0])**2
    # The proof allows leaving the dyadic orbitals alone or projecting away tiny
    # cross overlaps between the occupied and unoccupied groups.
    if correct:
        require(t["count"]==m and t["minsel"]>=F(3,5),"leading split")
    a=10*EPS
    # Uniform upper bound on minor errors, plus fixed-point coefficient truncation.
    beta=2*V*a+RND
    zlo=t["norm"]-beta
    require(zlo>0,"small norm")
    er=((30+abs(t["e"]))*beta)/zlo
    pr=(1+t["p"])*beta/zlo
    dr=16*(2*pr+1000*EPS+RND)
    return t,er,pr,dr

def show(value):
    return "%.12f"%float(value)

def radius(r):
    # Include the rounded decimal centre and round the radius outward to 12 places.
    return f"0.{int(r*10**12)+2:012d}"

def main(directory):
    result={}
    for i in (12,15,16,60):
        for tag in ("stripe","both","d"):
            q=read(directory/f"{tag}{i}.npz")
            pivot=(tag=="both" and i==60)
            t,er,pr,dr=certify(q,112,pivot)
            if tag=="stripe":require(t["pure"]==256 and t["count"]==112,"stripe")
            result[tag]=(t["e"],er)
            require(er<F(1,10_000_000),"energy radius")
            print(f"{tag:6s} {i:2d}  e={show(t['e'])}  radius<{radius(er)}",flush=True)
            if pivot:
                require(t["p"]-pr>F(97,100),"dominant component")
                s,se=result["stripe"]
                de=t["e"]-s
                rise=t["slope"]
                require(rise-dr>0,"phase slope")
                require(de+rise-er-se-dr>F(527,10**6),"phase inversion")
                require(de+er+se+F(504,1000)*(rise+dr)<0,"left of crossing")
                require(de-er-se+F(506,1000)*(rise-dr)>0,"right of crossing")
                print("  p",show(t["p"]),"slope",show(rise),"radius p, slope",
                      radius(pr),radius(dr),
                      "x_cross in (0.504,0.506)")
        s,se=result["stripe"]; c,ce=result["both"]; d,de=result["d"]
        sign=1 if i in (12,15) else -1
        require(sign*(c-s)-se-ce>F(58,10**6),"S and C")
        require(d-de>max(c+ce,s+se)+F(49,100),"D")
        print("  C-S",show(c-s),"ordering verified")
    print("All frozen-state comparisons passed.")

if __name__=="__main__":
    main(base/(sys.argv[1] if len(sys.argv)>1 else "cert"))
