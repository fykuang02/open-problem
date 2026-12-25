"""Exact witness for the specified finite local relaxation, standard library only."""
from pathlib import Path
from fractions import Fraction as F
from math import comb, lcm
from full_data import WORDS, SKEW
from full.moments import eval8
from thermal.moments6 import eval6

def need(v,msg='check failed'):
    if not v:raise ArithmeticError(msg)

def band(i):
    return F(comb(i,i//2)**2,4**i) if i%2==0 else F(0)
def dot(a,b):
    need(len(a)==len(b))
    return sum((x*y for x,y in zip(a,b) if x and y),F(0))
def moment_equations(v,spec):
    # spec[j][i] is [u^i] of nu(x^j | u)
    m6,m8,k,p,q,r,b,d,m,s,h,g,c,o1,o2,t,dr,mix,*diff=v
    def nu(i,j):return sum(a*4**i*band(i+l) for l,a in enumerate(spec[j]))
    def ny(i,j=0):return 4*nu(i,j+2)+nu(i+1,j+1)-4*nu(i,j)
    def nz(i,j=0):return ny(i+1,j)+4*ny(i,j+1)
    return [m6,m8,d,h+4*(k-p),g,
            k-nu(1,0),p-nu(1,2),q+nu(0,1),m-nu(2,1),s-nu(3,0),3*k-ny(0,1),
            64*o1-nz(2),64*o2-nz(1,1),t-(4*ny(1,2)+ny(2,1)-4*ny(1)),
            dr-nu(3,2),mix-ny(2,1),*diff]

def basis(j,i,degree):
    # Chebyshev T_{2*i+(j+1)%2}
    n=2*degree
    a=[1]+[0]*(n-1)
    b=[0,1]+[0]*(n-2)
    for _ in range(2*i+(j+1)%2):
        a,b=b,[-a[0]]+[2*t-s for s,t in zip(a[1:],b)]
    return [a if h==j else [0]*n for h in range(5)]
def form(v6,v8,degree,probe=None):
    ct=len(WORDS)+len(SKEW)
    states=[]
    # Optional additional measurement, removed before setting up the equations.
    import thermal.moments6 as m6, full.moments as m8
    extra=['XRRR','QXRRR']
    if probe is not None:
        m6.WORDS=m8.WORDS=WORDS+extra
    a6,a8=eval6(v6),eval8(v8)
    if probe is not None:
        m6.WORDS=m8.WORDS=WORDS
        for rows,offset,sign in [(a6,13,1),(a8,0,-1)]:
            for row in rows:
                i=offset+len(WORDS)
                probe.append([sign*(row[i+j]-7*row[offset+WORDS.index(w)])/6 for j,w in enumerate(('XR','QXR'))])
                del row[i:i+len(extra)]
    for a in a6:
        states.append([1,0,*a[:13],0,0,0,*a[13:]])
    for a in a8:
        states.append([0,1,*([0]*13),*a[-3:],*[-t for t in a[:-3]]])
    need(all(len(a)==18+ct for a in states))
    fs=[basis(j,i,degree) for j in range(5) for i in range(degree)]
    un=[[0] for _ in range(5)]
    cols=[moment_equations(a,un) for a in states]
    cols.extend(moment_equations([0]*(18+ct),f) for f in fs)
    rhs=[1,1]+[0]*(14+ct)
    return states,fs,cols,rhs

def solve(cols,rhs,ii,jj,fix):
    # Normalize columns to integers before fraction-free elimination.
    n=len(ii)
    need(n==len(jj)==len(set(ii))==len(set(jj)))
    need(all(0<=i<len(rhs) for i in ii) and all(0<=j<len(cols) for j in jj))
    free=[k for k in range(len(cols)) if k not in jj]
    need(len(free)==len(fix))
    A=[[F(cols[j][i]) for i in ii] for j in jj]
    A.append([F(rhs[i])-dot([cols[j][i] for j in free],fix) for i in ii])
    scales=[lcm(*(z.denominator for z in col)) for col in A]
    a=[list(row) for row in zip(*[[z.numerator*(c//z.denominator) for z in col] for col,c in zip(A,scales)])]
    prev=1
    for k in range(n):
        p=next(i for i in range(k,n) if a[i][k])
        a[p],a[k]=a[k],a[p]
        pivot=a[k][k]
        row=a[k][k+1:]
        for i in range(k+1,n):
            h=a[i][k]
            a[i][k+1:]=[(pivot*x-h*y)//prev for x,y in zip(a[i][k+1:],row)]
        prev=pivot
    w=[F(0)]*n
    for i in reversed(range(n)):
        w[i]=(a[i][-1]-dot(a[i][i+1:n],w[i+1:]))/a[i][i]
    ans=[F(0)]*len(cols)
    for j,t in zip(free,fix):ans[j]=t
    for j,t,c in zip(jj,w,scales):ans[j]=t*c/scales[-1]
    for i,(row,t) in enumerate(zip(zip(*cols),rhs)):
        need(dot(row,ans)==t,'equation '+str(i))
    return ans

def spectral_test(v,fs,co,count):
    _,_,k,p,q,r,b,d,m,s,h,g,c,*_=v
    n=len(fs[0][0])-1
    sigma=[[dot([f[j][i] for f in fs],co) for i in range(n+1)] for j in range(5)]
    mu=[[F(0)]*(n+1) for _ in range(5)]
    mu[0][0]=mu[2][0]=1
    mu[3][1]=r-1
    mu[4][0]=F(5,4)+b/8-c/48
    mu[4][2]=c/12-2*r+1
    # Verify the even fourth moments and the signed moment equations afresh.
    need(moment_equations(v,sigma)==[1,1]+[0]*(len(v)-4))
    def mu_y2(i):
        def a(t,j):return sum(h*band(l+t) for l,h in enumerate(mu[j]))
        return 16*(a(i,4)+2*a(i+1,3)+a(i+2,2)-2*a(i,2)-2*a(i+1,1)+a(i,0))
    need(mu_y2(0)==4+2*b and 32*mu_y2(4)-16*mu_y2(2)-mu_y2(0)/2==c)
    need(all(not z or (i+j)%2==1 for j,row in enumerate(sigma) for i,z in enumerate(row)))
    need(count>0)
    for sign in (-1,1):
        rows=[[F(x)+sign*y for x,y in zip(a,b)] for a,b in zip(mu,sigma)]
        den=lcm(*(z.denominator for row in rows for z in row))
        rows=[[int(z*den) for z in row] for row in rows]
        fac=lcm(*(comb(n,i) for i in range(n+1)))
        for k in range(-count,count):
            for j in range(n+1):
                w=[sum(comb(i,h)*k**(i-h)*comb(j,h)*(fac//comb(n,h)) for h in range(min(i,j)+1))*count**(n-i) for i in range(n+1)]
                a,b0,d0,e0,f0=[sum(x*y for x,y in zip(row,w)) for row in rows]
                need(a>0 and a*d0>b0**2 and (a*d0-b0**2)*f0+2*b0*d0*e0>a*e0**2+d0**3, f'Bernstein {sign} {k} {j}')
    print('Strictly positive Hankel coefficient matrices:',4*count*(n+1),flush=True)

def run():
    import witness_data as w
    probe=[]
    states,fs,cols,rhs=form(w.V6,w.V8,w.DEG,probe)
    ans=solve(cols,rhs,w.II,w.JJ,[F(a,w.DEN) for a in w.FIX])
    m=len(states)
    need(all(t>0 for t in ans[:m]),'weights')
    v=[dot(row,ans[:m]) for row in zip(*states)]
    print('Positive weights:',len(w.V6),'+',len(w.V8),'Equations:',len(rhs),'including',len(v)-18,'transfer/stationarity rows.')
    need(v[2]>F(w.CLAIM,1000) and w.CLAIM>=1274)
    print('K strictly above',w.CLAIM,'/ 1000, approximate',float(v[2]),flush=True)
    spectral_test(v,fs,ans[m:],w.COUNT)
    for name,row in zip(('four-neighbor','whole-star'),zip(*probe)):
        gap=dot(row,ans[:m])
        need(gap < -F(1,20) if name=='four-neighbor' else gap>F(3,40),'parity probe')
        print(name,'parity mismatch (star minus joint)',float(gap),'nonzero',gap!=0)
if __name__=='__main__':run()
