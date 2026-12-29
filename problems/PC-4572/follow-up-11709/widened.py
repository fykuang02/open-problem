"""Independent reproducible re-evaluation for PC-4572 with a two-sided control set.
Place this script next to matched.py from the previous manuscript.
"""
from matched import sector,probes,moments,orbit,rawmom,make,compare
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import root

# Frozen before the run. Add the reviewer example and reflect every nonzero gamma.
extra=[(True,-.30,.18),(True,.30,.18)]
for exact,gamma,aa in [(False,.10,(.19,.20,.21)),(True,.20,(.18,.20,.22,.24)),
                       (True,.30,(.17,.19,.20)),(True,.35,(.16,))]:
    extra.extend((exact,-gamma,a) for a in aa)
assert len(extra)==13

def trial(N,R):
    H,X,p,_,_=sector(N,R)
    E,V=eigh(H.toarray(),driver='evd')
    assert min(np.diff(E))>1e-9
    ii=np.flatnonzero(abs(E)<.5)
    B=V.T@X
    coeff,mom=moments(H,X,p)
    print('N R dim shell',N,R,len(E),len(ii),flush=True)
    def measure(k):
        w,vs=probes(H,X,p,R,k)
        err=0; retries=[]
        for exact,gamma,a in extra:
            measure=mom if exact else lambda u:rawmom(u,R)
            for initial in [.9,-.9]:
                guess=[-.32,initial]; seq=[]
                for t in (np.arange(k)+.5)*np.pi/(2*k):
                    u=orbit(t)
                    sol=root(lambda x:measure(make(x,a,gamma))-measure(u),guess,tol=1e-10)
                    q=make(sol.x,a,gamma)
                    e=max(abs(sol.fun))
                    if not (e<1e-8 and abs(np.linalg.norm(q)-1)<1e-9):
                        retries.append((a,gamma))
                        break
                    err=max(e,err)
                    seq.append(coeff(q));guess=sol.x
                if len(seq)==k:break
            assert len(seq)==k,(a,gamma)
            vs.append(np.stack(seq,axis=1))
        out=np.array([abs(B@x)**2@w for x in vs])
        assert abs(out.sum(1)-1).max()<1e-8
        print('additional moment residual %.3g'%err,'second seed',retries)
        return out
    grid=[measure(k) for k in [64,128,256]]
    v=grid[1]
    err=abs(v-grid[0]).max()
    print('max absolute quadrature difference %.6g'%err)
    for k,mat in zip((64,128,256),grid):
        d=abs(mat-v).max(axis=1)
        print('grid',k,'weight diff original+reviewer %.8g'%max(d[:16]),'all %.8g'%max(d),'indices >1e-8',np.where(d>1e-8)[0].tolist())
        print('counts over five original, reviewer-added, symmetric',*[int(sum(compare(mat[:j],ii)[1].min(0)>5)) for j in (15,16,28)])
    print('128 nodes')
    for label,matrix in [('original',v[:15]),('reviewer-added',v[:16]),('reviewer-as-target',v[[15]+list(range(1,15))]),('symmetric',v)]:
        scores=compare(matrix,ii)
        s=scores[1].min(0)
        a=s.argmax()
        print(label,len(matrix)-1,'controls, count >5',int(sum(s>5)),'best rank',ii[a]+1,'max %.9g'%s[a],'max min over radii %.9g'%scores.min((0,1)).max())
        if N==11 and R==4:print('rank2496 %.9g'%s[np.where(ii==2495)[0][0]])
    print(flush=True)
if __name__=='__main__':
    for z in [(9,3),(10,3),(11,3),(11,4)]:trial(*z)
