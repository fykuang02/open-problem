"""Fixed-charge, translation-invariant and full-space spectral checks."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
f=np.array([0,0,3+np.sqrt(5.),1,1])
omega=np.exp(2j*np.pi/5)
def kernel(N,q,p,f):
    # The integer code skips the last digit fixed by Q.
    d=5**(N-1)
    ids=np.arange(d,dtype=np.int32)
    if p is not None:
        ix=ids.copy()
        for j in range(N-1):
            ix=ix//5+5**(N-2)*(((q-(sum((ix//5**s)%5 for s in range(N-1))))%5))
            ids=np.minimum(ids,ix)
        labels=np.flatnonzero(ids==np.arange(d)).astype(np.int32)
    else:labels=ids
    m=len(labels)
    words=(labels[:,None]//5**np.arange(N-1))%5
    digits=np.column_stack((words,(q-words.sum(1))%5))
    power=np.array([5**i for i in range(N-1)]+[0])
    targets=np.full(d,-1,dtype=np.int32)
    shifts=np.zeros(d,np.int8)
    lengths=np.zeros(m,np.int32)
    for j in reversed(range(1 if p is None else N)):
        ix=np.roll(digits,j,axis=1)@power
        targets[ix]=np.arange(m)
        shifts[ix]=j
        lengths+=ix==labels
    lengths=(1 if p is None else N)//lengths
    ok=np.ones(m,dtype=bool) if p is None else ((p*lengths)%N==0)
    c=np.fft.fft(f)/5
    src=np.arange(m,dtype=np.int32)
    arr=[src]; data=[f[digits].sum(1)+N*c[0]]
    for i in range(N):
        j=(i+1)%N
        for k in range(1,5):
            ix=labels+power[i]*((digits[:,i]-k)%5-digits[:,i])+power[j]*((digits[:,j]+k)%5-digits[:,j])
            r=targets[ix]
            assert r.min()>=0
            arr.append(r)
            vals=c[k]*np.sqrt(lengths/lengths[r])
            if p:vals*=np.exp(2j*np.pi*p*shifts[ix]/N)
            data.append(vals)
    H=coo_matrix((np.concatenate(data),(np.concatenate(arr),np.tile(src,len(arr)))),shape=(m,m)).tocsr()
    if not np.all(ok):H=H[ok,:][:,ok]
    return H
def energies(N,q,p,f,count=2):
    H=kernel(N,q,p,f)
    rand=np.random.default_rng(42)
    v=rand.normal(size=H.shape[0])+1j*rand.normal(size=H.shape[0])
    assert abs(np.vdot(v,H@v).imag)<1.e-7
    ev,vec=eigsh(H,k=count,which='SA',tol=2e-10,v0=v,ncv=48)
    assert np.linalg.norm(H@vec-vec*ev)<1.e-7
    return np.sort(ev.real)

import sys
import tenpy
from tenpy.models.clock import ClockModel
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg

class Ty(ClockModel):
    def init_sites(self,params):
        z=super().init_sites(params)
        z.add_op('h',np.diag(f),hc='h')
        z.add_op('X2',np.linalg.matrix_power(np.roll(np.eye(5),1,axis=1),2),hc=False)
        z.add_op('X2hc',np.linalg.matrix_power(np.roll(np.eye(5),1,axis=1),3),hc='X2')
        return z
    def init_terms(self,params):
        self.add_onsite(1,0,'h')
        c=np.fft.fft(f)/5
        self.add_onsite(c[0].real,0,'Id')
        for k,a in [(1,'X'),(2,'X2')]:
            self.add_coupling(c[k],0,a,0,a+'hc',[1],plus_hc=True)

def solve(n,q,bond,sweeps,alt=False):
    model=Ty(dict(L=n,q=5,bc_x='periodic',bc_MPS='finite'))
    seed=[str(i%2) if alt else '0' for i in range(n-1)]
    seed.append(str((q-sum(map(int,seed)))%5))
    psi=MPS.from_product_state(model.lat.mps_sites(),seed,bc='finite',unit_cell_width=n)
    options=dict(trunc_params={'chi_max':bond,'svd_min':1.e-12},max_sweeps=sweeps,min_sweeps=sweeps-1,mixer=False,max_trunc_err=0.003,norm_tol=0.01,lanczos_params={'N_max':24},max_E_err=1.e-10)
    info=dmrg.run(psi,model,options)
    psi.canonical_form()
    result=float(model.H_MPO.expectation_value(psi).real)
    trunc=float(info['sweep_statistics']['max_trunc_err'][-1])
    ent=float(psi.entanglement_entropy()[n//2-1])
    assert trunc<.003 and (int(psi.get_total_charge(only_physical_legs=True)[0])%5)==q
    print('MPS',n,q,bond,int(alt),'%.6f %.7f %.5f'%(result,trunc,ent),flush=True)
    return result

def exact():
    # Reduction in the cyclotomic ring at omega=3 mod 11.
    p,z=11,3
    assert pow(z,5,p)==1 and z%p!=1
    f11=[0,0,(4+2*(z+pow(z,-1,p)))%p,1,1]
    c=[sum(a*pow(z,-j*k,p) for j,a in enumerate(f11))*pow(5,-1,p)%p for k in range(5)]
    def h(k,l):
        return c[l]*sum(c[r]*c[(k-r)%5]*(1-pow(z,r*l,p))*(1-pow(z,(k-r)*l,p)) for r in range(5))
    def b(k,l):
        return ((h(k,l)-h(l,k))*pow(c[k]*c[l]*(1-pow(z,k*l,p)),-1,p))%p
    loop=[b(k,l) for k,l in [(1,2),(2,3),(3,1)]]
    print('residue',f11,c,loop,sum(loop)%p)
    assert sum(loop)%p==3

    # Direct path matrices on N=3 free labels. Test all eigenvalues.
    F=omega**(-np.outer(np.arange(5),np.arange(5)))/np.sqrt(5)
    V=F.conj().T@np.diag(f)@F
    I=np.eye(5)
    words=np.indices((5,)*3).reshape(3,-1).T
    Hd=np.diag(f[(np.roll(words,-1,axis=1)-words)%5].sum(1))
    H=Hd+np.kron(np.kron(I,I),V)+np.kron(np.kron(I,V),I)+np.kron(np.kron(V,I),I)
    eig=np.sort(np.concatenate([np.linalg.eigvalsh(kernel(3,q,None,f).toarray()) for q in range(5)]))
    assert np.max(abs(np.linalg.eigvalsh(H)-eig))<1.e-10
    print('all 125 levels matched N=3')
    vals=[]
    for q in range(5):
        ev=energies(5,q,None,f)
        split=np.sort(np.concatenate([energies(5,q,k,f) for k in range(5)]))
        assert np.max(abs(split[:2]-ev))<1.e-8
        vals.append(ev[0])
        print('ED 5',q,'%.8f %.8f'%tuple(ev))
    return vals

if __name__=='__main__':
    np.random.seed(145)
    print('TeNPy',tenpy.__version__)
    if '--momentum' in sys.argv:
        for q in range(5):
            print('k=0 N=10',q,energies(10,q,0,f),flush=True)
    elif '--larger' in sys.argv:
        for n,q in [(15,2),(15,4),(20,1),(20,0),(20,2),(20,3),(20,4)]:
            solve(n,q,96,7)
    elif '--alternate' in sys.argv:
        for n in (15,20):
            for q in (0,2,4):
                solve(n,q,72,7,True)
    else:
        vals=exact()
        assert abs(solve(5,1,30,5)-vals[1])<1.e-7
        for n in (10,15,20):
            row=np.array([solve(n,q,64,6) for q in range(5)])
            print('N times gap to minimum',n,np.round(n*(row-min(row)),4),flush=True)
