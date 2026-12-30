"""Compare the integer coefficient recurrence with a direct Fock-space action before the large run."""
from check_fock import matrices,amplitudes,Lattice,np
from certify import certify,B,require
from h9 import tr

def check():
    l=Lattice(4,2)
    for params in [(1.25,-.2,.35),(1.4,-.1,.09)]:
        w,_=l.start(*params)
        canon=l.canonical(w)[0]
        if params[0]==1.4:
            rng=np.random.default_rng(834)
            pa=np.full((l.b,l.n),.08)
            pa[0,:2]=.88
            for side,prob in ((slice(0,l.n),pa),(slice(l.n,None),1-pa)):
                unit=np.linalg.qr(rng.normal(size=(l.b,l.n,l.n)))[0]
                canon[:,side]=unit*np.sqrt(prob[:,None,:])
        q=np.rint(B*canon).astype(np.int64)
        t,er,pr,dr=certify(q,2)
        u=q.astype(float)/B
        c,a=matrices(l.v,l.m)
        psi,prob=amplitudes(l,u,a)
        hop=np.einsum('ij,ika,jkb->ab',np.rint(l.Tfull),c,c,optimize=True)
        onsite=(a[:,None,:,None]==a[None,:,None,:]).sum(axis=(2,3))
        def energy(p):
            return np.sum(p*(hop@p+p@hop.T+8*onsite*p))/l.v
        diff=abs(float(t["e"])-energy(psi))
        require(diff<float(er),"Fock energy")
        require(abs(float(t["norm"])-prob)<2e-11,"Fock norm")
        print("Fock norm, energy discrepancy",abs(float(t["norm"])-prob),diff)
        if t["count"]==2 and float(t["minsel"])>.6:
            t,er,pr,dr=certify(q,2,True)
            keep=(u[:,:l.n]**2).sum(axis=1)>(u[:,l.n:]**2).sum(axis=1)
            ref=np.empty_like(u)
            ref[:,:l.n]=u[:,:l.n]*keep[:,None,:]
            ref[:,l.n:]=u[:,l.n:]*(~keep[:,None,:])
            phi,_=amplitudes(l,ref,a)
            p=np.vdot(psi,phi)
            slope=(energy(psi-2*p*phi)-energy(psi))/2
            require(abs(p*p-float(t["p"]))<float(pr),"p")
            require(abs(slope-float(t["slope"]))<float(dr),"phase")
            print("p, slope discrepancy",abs(p*p-float(t["p"])),abs(slope-float(t["slope"])))

if __name__=="__main__":check()
