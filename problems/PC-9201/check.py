"""Energy-matched states, entropy derivative and commutator eigenspaces."""
import os
for k in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
def obs(t,x,p,e):
    U=np.array([[np.cos(t)*np.cos(x)*np.exp(.5j*e),np.cos(t)*np.sin(x)*np.exp(-.5j*e)],[0,0]])
    D=np.array([[0,0],[np.sin(t)*np.sin(x)*np.exp(1j*(p-.5*e)),np.sin(t)*np.cos(x)*np.exp(1j*(p+.5*e))]])
    A=np.array([U,D])
    I,X,Y,Z=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])])
    aux=[]
    for op in (I,X,Y,Z):
        aux.append(sum(np.kron(V,W.conj())*op[j,i] for i,V in enumerate(A) for j,W in enumerate(A)))
    vals,R=np.linalg.eig(aux[0])
    idx=np.argmax(np.abs(vals))
    l=np.linalg.inv(R)[idx];r=R[:,idx];aux=np.array(aux)/vals[idx]
    def avg(s):
        a=l
        for i in s:a=a@aux['IXYZ'.index(i)]
        return (a@r).real
    q=np.linalg.eigvals(l.reshape(2,2).T@r.reshape(2,2)).real
    return np.array([avg('X'),avg('Y'),avg('Z'),avg('ZZ'),avg('X')+avg('ZZ')+.4*avg('Z'),-q@np.log(q)]),avg,A
from itertools import product
from collections import defaultdict
from math import sqrt
def words(k):
    return [(''.join(w)) for l in range(1,k+1) for w in product("IXYZ",repeat=l)
            if w[0]!='I' and w[-1]!='I' and w<=w[::-1]]
def deriv(w):
    s="I"+w+"I"
    out=defaultdict(int)
    # 5 i [H,.]/2
    for a,c in [('X',5),('Z',2),('ZZ',5)]:
        for i in range(len(s)-len(a)+1):
            phase=1+0j;u=list(s)
            for j,b in enumerate(a,i):
                if u[j]=='I':u[j]=b
                elif u[j]==b:u[j]='I'
                else:
                    phase*=1j if b+u[j] in ('XY','YZ','ZX') else -1j
                    u[j]=next(x for x in 'XYZ' if x!=u[j] and x!=b)
            if phase.imag:
                z=''.join(u).strip('I')
                out[min(z,z[::-1])]-=int(phase.imag)*c
    return out
def gram(r,odd):
    W=[w for w in words(r) if w.count('Y')%2==odd]
    out=[deriv(w) for w in W]
    Y=sorted(set().union(*out));idx={w:i for i,w in enumerate(Y)}
    q=np.zeros((len(Y),len(W)),dtype=np.int64)
    for i,col in enumerate(out):
        for w,v in col.items():q[idx[w],i]=v
    def norm(w):return 1+(w==w[::-1])
    from scipy.sparse import csr_matrix
    a=csr_matrix(q)
    G=(a.T@a.multiply(np.array([norm(w) for w in Y])[:,None])).toarray()
    B=np.diag(np.array([norm(w) for w in W]))
    return W,G,B
def brackets():
    # Interval evaluation with outward rounding, independent of transfer eigenvectors.
    from mpmath import iv as v
    v.dps=30
    def test(t):
        x,p,e=map(v.mpf,['.9','4.888','.2607'])
        c,s=v.cos(t),v.sin(t)
        a,b=v.cos(x),v.sin(x)
        W=[[c*a,c*b],[s*b,s*a]]
        D=[[e/2,-e/2],[p-e/2,p+e/2]]
        T=[[z*z for z in row] for row in W]
        f,h=T[0];j,k=T[1]
        lam=(f+k+v.sqrt((f-k)**2+4*h*j))/2
        r=[h,lam-f]; l=[j,lam-f]
        dot=l[0]*r[0]+l[1]*r[1]
        z=(l[0]*r[0]-l[1]*r[1])/dot
        zz=sum((-1)**(i+w)*l[i]*r[w]*T[i][w] for i in range(2) for w in range(2))/(lam*dot)
        xx=sum(2*l[i]*r[w]*W[i][0]*W[i][1]*W[0][w]*W[1][w]*v.cos(D[i][0]-D[i][1]+D[0][w]-D[1][w])
               for i in range(2) for w in range(2))/(lam**2*dot)
        q=v.sin(2*x)**2
        det=l[0]*l[1]*r[0]*r[1]*c*c*s*s*(1-q*v.cos(e)**2)/(lam*dot)**2
        mu=(1-v.sqrt(1-4*det))/2
        ent=-mu*v.ln(mu)-(1-mu)*v.ln(1-mu)
        slope=v.ln((1-mu)/mu)*(-2*q*v.sin(2*e)*det/(1-q*v.cos(e)**2))/(1-2*mu)
        return zz+xx+z*v.mpf('.4'),ent,slope
    assert test(v.mpf('.4325'))[0]>v.mpf('.1901')
    assert test(v.mpf('.4326'))[0]<v.mpf('.18999')
    _,ent,slope=test(v.mpf(['.4325','.4326']))
    assert ent>v.mpf('.080') and ent<v.mpf('.081')
    assert slope>v.mpf('-.544') and slope<v.mpf('-.539')
    print('Orbit-near bracket: 0.080 < entropy < 0.081 and -0.544 < initial slope < -0.539')
brackets()
from scipy.optimize import brentq
import scipy.linalg as la
def setups():
    data=[]
    for e,x,p,t in [(.1,.9,1.17,3.86),(-.32,.9,1.6,4.28),(.2607,.9,4.888,.4308)]:
        theta=brentq(lambda z:obs(z,x,p,e)[0][4]-.19,t-.02,t+.02,xtol=1.e-15)
        arr,avg,A=obs(theta,x,p,e)
        data.append(avg)
        def f(z):return -(z*np.log(z)+(1-z)*np.log(1-z))
        y=brentq(lambda z:f(z)-arr[-1],.00001,.499)
        q=np.sin(2*x)**2
        dy=-2*q*np.sin(2*e)*y*(1-y)/(1-q*np.cos(e)**2)
        sent=np.log((1-y)/y)*dy/(1-2*y)
        def sshift(u):return obs(theta,x,p,e-2*u)[0][-1]
        assert abs((sshift(1.e-6)-sshift(-1.e-6))/(2.e-6)-sent)<1.e-6
        print('theta %.10f'%theta,'X,Y,Z,ZZ,energy,S0',np.round(arr,7),'entropy derivative %.7f'%sent)
    return data

def certificate(G,B):
    A=64*G-289*B
    T=100000
    X=np.rint(T*la.solve_triangular(la.cholesky(A),np.eye(len(A)))).astype(np.int64)
    def exactprod(M,N):
        assert int(np.abs(M).max())*int(np.abs(N).max())*len(N) < 2**62
        return M@np.ascontiguousarray(N)
    err=exactprod(X.T,exactprod(A,X))-T*T*np.eye(len(A),dtype=np.int64)
    assert 4*sum(int(x)**2 for x in err.flat)<T**4
    print('Odd-sector integer certificate passed at 0.85')
data=setups()
for n in range(3,7):
    W,G,B=gram(n,0)
    e,Q=la.eigh(.16*G,B)
    h=(Q.T@(B@np.array([{'ZZ':1.,'X':1.,'Z':.4}.get(w,0.) for w in W])))
    assert np.max(abs(h[1:]))<1.e-9
    c=np.array([[avg(w) for w in W] for avg in data])
    vals=np.sqrt(abs(e))
    use=(vals<.85)&(vals>.0001)
    if n==6:
        print("range six total even contrast",round(float(np.linalg.norm(np.sqrt(2)*(c[0]-c[1])@Q)),7))
    projections=np.sqrt(2)*(c@Q)
    delta=projections[0]-projections[1]
    print('range',n,'min nonenergy %.7f'%vals[1],'slow count',use.sum(),'contrast norm below 0.85 %.7f'%la.norm(delta[use]),'first contrasts',np.round(abs(delta[1:5]),6))
    assert np.max(abs(delta[0]))<1.e-9
    if n==6:
        W,G,B=gram(n,1)
        certificate(G,B)
        print('odd minimum %.7f'%np.sqrt(la.eigvalsh(.16*G,B)[0]))
