"""Projection contour and symmetry checks. No files changed other than the audit table."""
from h9 import Lattice,np,orth,tr
from observe import measure
from phase import coefficients
from run import base,dump,starts
import csv
from scipy.optimize import brentq

def require(ok,msg):
    if not ok:raise ArithmeticError(msg)

def branch(l,w):
    _,a=measure(l,w)
    n=a['density']
    def mode(v,x,y):
        return abs(np.mean(np.tile(v,l.b)*np.exp(2j*np.pi/l.L*(x*l.x+y*l.y))))
    return mode(n[0]+n[1],2,0),mode((n[0]-n[1])/2,7,8)

def reality(l,w):
    # Numerical test of the two-row standing-wave reduction used for products of entries.
    p=w@tr(w)
    eq=max(np.max(abs(p[k]-p[k+1])) for k in (1,3,5))
    z=np.arange(2*l.n)//l.L%2
    odd=np.max(abs(p[-1][z[:,None]!=z]))
    return max(eq,odd)

def reweight(l,w):
    p=np.linalg.eigvalsh(tr(w[:,:l.n])@w[:,:l.n])
    def count(u):
        s=np.exp(2*u)
        return np.sum(p*s/(1-p+p*s))-l.m
    t=1.1 if np.sum(p*(1-p))<1e-8 else np.exp(brentq(count,-6,6))*.97
    v=w.copy()
    v[:,:l.n]*=t
    return orth(v),t

def verify():
    l=Lattice()
    rows=[]
    for folder in ("main","restricted","half","full"):
        with (base/folder/"history.csv").open(encoding="utf-8") as f:
            history=list(csv.DictReader(f))
        e=[]
        for tag in ("stripe","both","d"):
            x=[r for r in history if r["start"]==tag]
            require(len(x)==(121 if folder=="half" else 61),"effort")
            y=np.array([float(r["e"]) for r in x])
            require(max(np.diff(y))<1e-12,"energy increase")
            e.append(y)
        dc=e[1]-e[0]
        crossings=(np.flatnonzero(np.sign(dc[:-1])!=np.sign(dc[1:]))+1).tolist()
        print(folder,"crossing steps",crossings,"final C-S",dc[-1],flush=True)
        require(crossings=={"main":[16],"half":[33],"full":[22],"restricted":[]}[folder],"unexpected crossing")
        with (base/folder/"measurements.csv").open(encoding="utf-8") as f:
            meas=list(csv.DictReader(f))
        with (base/folder/"momenta.csv").open(encoding="utf-8") as f:
            maps=list(csv.DictReader(f))
        for row in meas:
            tag,i=row["start"],int(row["i"])
            w=np.load(base/folder/f"{tag}{i}.npy")
            frozen_error=""
            if folder=="main" and i in (12,15,16,60):
                with np.load(base/"cert"/f"{tag}{i}.npz") as pack:
                    q=pack["q"].astype(float)/2**53
                frozen_error=float(np.linalg.norm(w@tr(w)-q@tr(q)))
                require(frozen_error<1e-9,"frozen orbitals differ from saved numerical subspace")
            if i==0:
                ref,_=l.start(*starts[tag])
                require(np.max(abs(ref@tr(ref)-w@tr(w)))<1e-9,"wrong start")
            if folder!="main" and i not in (60,120):continue
            v,t=reweight(l,w)
            obs,arr=measure(l,v,order=263)
            diff=max(abs(obs[k]-float(row[k])) for k in obs if k not in ("prob","sum_error","N_peak","S_peak"))
            grid=[r for r in maps if r['start']==tag and int(r['i'])==i]
            require(len(grid)==256,"missing grid")
            for key in ("charge","spin","longitudinal","raw","connected"):
                reference=np.array([float(r[key]) for r in grid]).reshape(l.L,l.L)
                diff=max(diff,np.max(abs(arr[key]-reference)))
            err=reality(l,w)
            dens=arr["density"]
            density=np.tile(dens[0]+dens[1],l.b)
            magnet=np.tile((dens[0]-dens[1])/2,l.b)
            C=abs(np.mean(density*np.exp(2j*np.pi/l.L*(2*l.x))))
            M=abs(np.mean(magnet*np.exp(2j*np.pi/l.L*(7*l.x+8*l.y))))
            if folder=="main" and i==0:
                if tag=="d":
                    require(max(C,M)<1e-10 and obs["Q"]>.007,"uniform seed")
                else:
                    require(min(C,M)>.08,"stripe seed")
                    require(abs(obs["Q"])<1e-12 if tag=="stripe" else obs["Q"]>.007,"pair seed")
            require(err<1e-8 and diff<2e-6,"contour or symmetry check")
            rows.append(dict(run=folder,start=tag,i=i,scale=t,prob263=obs["prob"],difference=diff,
                             symmetry=err,C_abs=C,M_abs=M,Q=obs["Q"],sum_error=obs["sum_error"],
                             frozen_error=frozen_error))
            if folder=="main" and tag=="both" and i==60:
                d,_=coefficients(l,v)
                with (base/folder/"phase.csv").open(encoding="utf-8") as f:
                    s=next(y for y in csv.DictReader(f) if y["i"]=="60")
                require(abs(d["e"]-float(s["slope_e"]))<1e-10,"phase slope")
    for name in ("main","restricted","half","full"):
        print(name,"largest moment/grid change",
              max(r["difference"] for r in rows if r["run"]==name),
              "largest block residual",max(r["symmetry"] for r in rows if r["run"]==name))
    dump(base/"checks.csv",rows)

if __name__=="__main__":verify()
