"""Independent Pauli algebra, many-body propagator, and ramp checks."""
from math import sqrt
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

I = np.eye(2,dtype=complex)
X = np.array([[0,1],[1,0]],complex)
Y = np.array([[0,-1j],[1j,0]],complex)
Z = np.diag([1.,-1.])
pauli = [I,X,Y,Z]
P = np.eye(4)[[0,2,1,3]]
local = [np.kron(p,q) for p in pauli for q in pauli]
norm = np.linalg.norm
def matrix(f):
    return np.array([[np.vdot(p,f(q))/4 for q in local] for p in local])

grad = matrix(lambda a:(a-P@a@P)/sqrt(2))
B = matrix(lambda a:1j*P@a)
H = matrix(lambda a:1j*(P@a-a@P))
noise = matrix(lambda a:P@a@P-a)
assert norm(grad.conj().T@B@grad-H)<1.e-13
assert norm(grad.conj().T@grad+noise)<1.e-13
assert norm(1j*P@(local[12]-local[3])-(local[9]-local[6]))<1.e-13

N = 6
dim = 4**N

def embed(A,i):
    a,b=4**i,4**((i+1)%N)
    j=np.arange(dim)
    s=j[(j//a%4==0)&(j//b%4==0)]
    x,y=np.nonzero(abs(A)>1.e-14)
    row=(x//4*a+x%4*b)[:,None]+s
    col=(y//4*a+y%4*b)[:,None]+s
    data=np.repeat(A[x,y],len(s))
    return coo_matrix((data,(row.ravel(),col.ravel())),shape=(dim,dim)).tocsr()

G = sum(embed(H,i) for i in range(N))
S = sum(embed(noise,i) for i in range(N))
assert norm((G+G.getH()).data)<1.e-13
e = np.zeros(dim,complex)
k = 2*np.pi/N
for i in range(N):
    e[3*4**i] = np.exp(1j*k*i)/sqrt(N)
om = abs(1-np.exp(1j*k))**2
assert norm(S@e+om*e)<1.e-12
for J,gamma in [(0.,.3),(.2,1.),(1.,.3),(1.,.04)]:
    L = (J*G+gamma*S).tocsr()
    data = expm_multiply(L,e,start=0.,stop=2.,num=21)
    curve=data@e.conjugate()
    assert max(abs(curve.imag))<2.e-12
    t=np.linspace(0,2,21)
    loss=1-curve.real
    assert np.all(loss>=-1.e-12)
    assert np.all(loss<=om*t*(gamma+J**2/gamma)+1.e-12)
    if J==0:
        assert norm(curve-np.exp(-gamma*om*t))<1.e-12
    print('N=6 J,gamma',J,gamma,'C(k,1), C(k,2)',*(round(x,8) for x in curve.real[10::10]))

# Evaluate the bond at zero via sparse unscaled W strings on a much larger ring.
# A W reversed in orientation carries a minus sign. Work on the line to avoid wrapping.
def add(v,x,y,a):
    if x>y:
        x,y,a=y,x,-a
    v[x,y]=v.get((x,y),0)+a

def sw(x):
    return 1-x if x in (0,1) else x

for R in (1,4,16,64,256):
    k = 1/R
    h=np.arange(R,-1,-1)/R
    v={}
    for r in range(1,R+1):
        for x in {0,1,-r,1-r}:
            a=np.exp(1j*k*x)*h[r-1]/2
            add(v,x,x+r,a)
            add(v,sw(x),sw(x+r),-a)
    add(v,0,1,-1.)
    defect=sum(abs(a)**2 for a in v.values())
    formula=.5*(norm(np.diff(h))**2+norm(h[1:]-np.exp(1j*k)*h[:-1])**2)
    assert abs(defect-formula)<1.e-12
    assert sqrt(defect)<=1/sqrt(R)+abs(1-np.exp(1j*k))*sqrt(R/2)
    print('R',R,'defect^2',format(defect,'.9g'),'scaled',round(R*defect,7))

# Radial current control with a disordered next-neighbor perturbation.
k = 2*np.pi/N  # restore the original Fourier mode after the ramp sweep
XY = (np.kron(X,X)+np.kron(Y,Y))/2
diag = .814*np.kron(Z,Z)+.133*np.kron(I,Z)
for single in (local[12],local[3]):
    assert norm((XY+diag-P)@single-single@(XY+diag-P))<1.e-13
Jxr = np.array([[.8+.13*np.sin(i),np.cos(.7*i)/8] for i in range(N)])
source = np.zeros(dim,complex)
basis = []
for i in range(N):
    for r in (1,2):
        j=(i+r)%N
        f=np.zeros(dim,complex)
        f[2*4**i+4**j]=1/sqrt(2)
        f[4**i+2*4**j]=-1/sqrt(2)
        source += sqrt(2/N)*Jxr[i,r-1]*(np.exp(1j*k*i)-np.exp(1j*k*j))*f
        basis.append(f)
# Embed the same two-spin commutator without tying its range to a nearest neighbor.
def two_site(i,j):
    a,b=4**i,4**j
    z=np.arange(dim)
    s=z[(z//a%4==0)&(z//b%4==0)]
    x,y=np.nonzero(abs(H)>1.e-14)
    row=(x//4*a+x%4*b)[:,None]+s
    col=(y//4*a+y%4*b)[:,None]+s
    return coo_matrix((np.repeat(H[x,y],len(s)),(row.ravel(),col.ravel())),shape=(dim,dim)).tocsr()

A=sum(Jxr[i,r-1]*two_site(i,(i+r)%N) for i in range(N) for r in (1,2))
assert norm(A@e-source)<1.e-12
basis=np.array(basis)
test=basis.copy()
test[1::2]-=basis[::2]
# Restrict to all X,Y two-body unordered antisymmetric pairs (including diameters).
pairs=[]
for i in range(N):
    for j in range(i+1,N):
        f=np.zeros(dim)
        f[2*4**i+4**j]=1/sqrt(2)
        f[4**i+2*4**j]=-1/sqrt(2)
        pairs.append(f)
pairs=np.array(pairs)
G0=-pairs@(S@pairs.T)
Q0=test@pairs.T
assert norm(S@pairs.T+pairs.T@G0)<1.e-12
assert np.linalg.eigvalsh(G0-Q0.conj().T@Q0).min()>-1.e-10
print('long-range commutator and radial form verified on',len(pairs),'pairs')
for m in (2,3,5):
    z=np.diag(np.arange(m)-(m-1)/2)
    z=z*sqrt(m/np.trace(z@z))
    swap=np.eye(m*m).reshape(m,m,m,m).transpose(1,0,2,3).reshape(m*m,m*m)
    pair=1j*swap@(np.kron(z,np.eye(m))-np.kron(np.eye(m),z))/sqrt(2)
    assert abs(norm(pair)-m)<1.e-12 and norm(swap@pair@swap+pair)<1.e-12
    for i in (0,1):
        assert norm(np.trace(pair.reshape(m,m,m,m),axis1=i,axis2=i+2))<1.e-12
print('unit antisymmetric pair and zero partial traces for m=2,3,5')

# Stationary period-two cell on the infinite line. Truncate potential span only.
# Each column is a complete translated Pauli word of a fixed environment phase.
from itertools import product
from functools import lru_cache

orbits = [(p,q) for p in range(4) for q in range(p)]
antisym = np.array([(local[4*p+q]-local[4*q+p])/sqrt(2) for p,q in orbits])
block = np.array([[np.vdot(a,1j*P@z)/4 for z in antisym] for a in antisym])
assert norm(block.imag)<1.e-12 and norm(block.T+block)<1.e-12
block = block.real
iu,iw = orbits.index((3,0)),orbits.index((2,1))
assert abs(block[iw,iu]-1)<1.e-12

@lru_cache(None)
def gradients(cutoff):
    period = 2
    cols = []
    contexts = {(phase,()):phase for phase in range(period)}
    for length in range(1,cutoff+1):
        for word in product(range(4),repeat=length):
            if not word[0] or not word[-1]:
                continue
            for refphase in range(period):
                # Remove the three constant one-particle potentials.
                if length==1 and refphase==0:
                    continue
                col = {}
                for left in range(1-length,2):
                    phase = (refphase-left)%period
                    letters = {left+x:v for x,v in enumerate(word) if v}
                    i,j = letters.pop(0,0),letters.pop(1,0)
                    if i==j:
                        continue
                    key = (phase,tuple(sorted(letters.items())))
                    label = contexts.setdefault(key,len(contexts))
                    row = 6*label + orbits.index((max(i,j),min(i,j)))
                    col[row] = col.get(row,0)+(1 if i>j else -1)
                cols.append(col)
    # Add the proved limiting constant-current gradient, unavailable at finite cutoff.
    cols.append({6*i+iw:1 for i in range(period)})
    gradmat = np.zeros((len(contexts)*6,len(cols)))
    for c,col in enumerate(cols):
        for row,z in col.items():
            gradmat[row,c] = z/sqrt(period)
    u = np.zeros((len(gradmat),1))
    u[iu:period*6:6,0] = 1/sqrt(period)
    assert norm(u.T@gradmat)<1.e-12
    phases = np.array([key[0] for key in contexts])
    return gradmat,u,phases

def cell(cutoff,g,j):
    g,j=np.asarray(g),np.asarray(j)
    gradmat,u,phases=gradients(cutoff)
    def action(y):
        z=y.reshape(-1,6,y.shape[1])
        return (g[phases,None,None]*z-j[phases,None,None]*(block@z)).reshape(y.shape)
    matrix=gradmat.T@action(gradmat)
    coef=np.linalg.solve(matrix,-gradmat.T@action(u))
    Xcell=u+gradmat@coef
    flux=action(Xcell)
    Dcell=np.vdot(u,flux)
    assert norm(gradmat.T@flux)<1.e-10
    density=np.repeat(g[phases],6)
    assert abs(Dcell-np.dot(density,Xcell.ravel()**2))<1.e-10
    c=g+j*j/g
    r,s=1/c,j/(g*g+j*j)
    L=1/(np.mean(1/g)-np.mean(j/g)**2/np.mean(c))
    theta=np.mean(j/g)/np.mean(c)
    a=sqrt(2)*Xcell[iu:12:6,0]
    d=sqrt(2)*Xcell[iw:12:6,0]
    assert norm(g*a+j*d-Dcell)<1.e-10
    assert abs(np.mean(g*d-j*a))<1.e-10
    for t,v,difference in ((L*(1-theta*j)/g,[L*theta]*2,Dcell-L),
                           (Dcell*r,Dcell*s,Dcell-Dcell**2*np.mean(r))):
        err=Xcell.ravel().copy()
        err[iu:12:6]-=np.array(t)/sqrt(2)
        err[iw:12:6]-=np.array(v)/sqrt(2)
        assert abs(err**2@density-difference)<1.e-10
    # Q is the projector onto the alternating environment mode.
    upper=1/(np.mean(r)+min(g)*np.var(s)/2)
    assert L-1.e-10<=Dcell<=upper+1.e-10
    return Dcell,L,upper

# Three tests of the cell equation: tuned coefficients, varying s,
# and a weak alternating coherent coupling with known second-order coefficient.
gamma_arc=np.array([1.,.8])
j_arc=np.array([1.,.4])
assert np.ptp(j_arc/(gamma_arc**2+j_arc**2))<1.e-14
for radius in (1,2,3,4):
    C0,lo,hi=cell(radius,gamma_arc,j_arc)
    assert abs(C0-4/3)<1.e-10 and abs(lo-hi)<1.e-10
    C1,lo,hi=cell(radius,[.7,1.4],[.55,-.75])
    # For span one the test space contains exactly centered u and constant w
    # in the driven channel. It attains L, before the neighbor test is added.
    if radius==1:
        assert abs(lo-C1)<1.e-10
    else:
        assert lo<C1<hi
    weak=.02
    C2,_,_=cell(radius,[1.,1.],[weak,-weak])
    coeff=(C2-1)/weak**2
    if radius>=2:
        assert .5/(1+weak**2)-1.e-10<=coeff<=.5+1.e-10
    print('period-two span',radius,'arc',round(C0,8),'untuned',round(C1,8),
          'alternating finite-Galerkin quotient',round(coeff,8))

# Minimize the independently assembled finite distance action, including
# its open far boundary. Compare to the infinite-distance symbol in section 12.
from scipy.linalg import solve_banded
R=1200
for q in (0.,.008,.17,1.1,np.pi):
    diagonal=np.full(R,2.)
    # squared gradient norm includes the first coefficient's unit penalty
    interaction=-.5*(1+np.exp(1j*q))
    data=np.array([np.full(R,np.conj(interaction)),diagonal,np.full(R,interaction)])
    v=np.zeros(R)
    v[0]=1
    first=solve_banded((1,1),data,v)[0].real
    target=1/(1+abs(np.sin(q/2)))
    assert -1.e-12<=target-first<=1/R
    print('symbol',round(q,6),'finite',round(first,8),'infinite',round(target,8))
pgrid=(np.arange(50000)+.5)*(2*np.pi/50000)
iid=np.mean(1/(1+abs(np.sin(pgrid/2))))
assert abs(iid-2/np.pi)<1.e-9
off=np.mean(1/(1+abs(np.sin(pgrid/2)))**2)-iid**2
assert abs(off-(4/(3*np.pi)-4/np.pi**2))<1.e-9
print('iid variance coefficient',round(iid,8),'offsite squared weight',round(off,8))

# Triple-word test of both rigidity coefficients with arbitrary local data.
P01=np.kron(P,I)
P12=np.kron(I,P)
def triple(a,b,c):
    return np.kron(np.kron(a,b),c)
def current(a,b):
    return 1j*(a@b-b@a)
for j0,j1,f01,f12,f02 in [(.3,-.7,1.,2.,3.),(1.,2.,.1,.4,-.3),(-1.,1.,1.,-1.,0.)]:
    source=(f01*(triple(Y,X,I)-triple(X,Y,I))
           +f12*(triple(I,Y,X)-triple(I,X,Y))
           +f02*(triple(Y,I,X)-triple(X,I,Y)))/2
    image=current(j0*P01+j1*P12,source)
    assert abs(np.vdot(triple(Z,X,X),image)/8+j0*(f02-f12)/2)<1.e-12
    assert abs(np.vdot(triple(X,X,Z),image)/8+j1*(f01-f02)/2)<1.e-12
print('two triple-word rigidity coefficients checked')
