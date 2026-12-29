"""Chain-cluster estimates for the 16x16 archive. See SPECTRA16.md."""
from pathlib import Path
import argparse
import csv
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))

import numpy as np
from archive16 import STATES, load_runs, require, weights


def fields(occ):
    """Occupations [chain, spin, x, y] -> normalized Fourier modes [chain, field, k, l]."""
    up, down = occ[:,0], occ[:,1]
    charge, sz = up+down-7/8, (up-down)/2
    h = np.stack((charge,sz),axis=1)
    f = 16*np.fft.ifft2(h)  # exp(+i k.r) / sqrt(V)
    d = (up*down).sum((1,2))
    sums = np.stack((224+2*d-224**2/256, (224-2*d)/4),axis=1)
    require(np.max(np.abs((abs(f)**2).sum((2,3))-sums)) < 2e-11, "Parseval")
    require(np.all(f[:,:,0,0] == 0), "zero mode")
    rev = (-np.arange(16))%16
    require(np.max(abs(f[:,:,rev,:][:,:,:,rev]-f.conj())) < 1e-12, "conjugation")
    # Check all 256 modes by a direct exponent matrix on five records per input.
    r = np.indices((16,16)).reshape(2,256)
    mat = np.exp(2j*np.pi*(r.T@r)/16)/16
    sample = np.array([0,1,98,len(h)//2,len(h)-1])
    require(np.max(abs(h[sample].reshape(-1,256)@mat - f[sample].reshape(-1,256))) < 1e-12,
            "direct transform")
    return f


def err(sample):
    """Delete-one-chain jackknife standard error."""
    n = len(sample)
    return np.sqrt(n-1)*np.std(sample,axis=0,ddof=0)


def ratio(sums, denom):
    # One contribution per chain. Multi-pass records are grouped before deletion.
    tot,wt = sums.sum(axis=0),denom.sum()
    factors = (wt-denom).reshape((-1,)+(1,)*(sums.ndim-1))
    return tot/wt, (tot-sums)/factors


def spectra(f,w):
    """Input [pass, chain, field, k, l], [pass, chain]."""
    require(f.shape[:2] == w.shape and f.shape[2:] == (2,16,16), "rows")
    require(np.isfinite(w).all() and np.all(w>0), "weights")
    ww = w[...,None,None,None]
    wn = w.mean(axis=0)
    full, loo = ratio((ww*abs(f)**2).mean(axis=0),wn)
    mu, lm = ratio((ww*f).mean(axis=0),wn)
    meanpower, lmeanpower = abs(mu)**2, abs(lm)**2
    con, lc = full-meanpower, loo-lmeanpower
    require(np.min(con) >= -1e-12,"negative sample variance")
    return ((full,loo),(meanpower,lmeanpower),(con,lc))


def momenta():
    # One representative of k and -k. Fixed points kept only once.
    return [(i,j) for i in range(16) for j in range(16)
            if (0,0)<(i,j)<=((-i)%16,(-j)%16)]


def pick(table,ch,q):
    return table[(...,ch,*q)]


def summary(v,j):
    return f"{v:.7f} ({err(j):.7f})"


def ranking(pair,ch,allowed):
    values, deletes = pair
    modes = sorted(allowed,key=lambda q:-pick(values,ch,q))
    # The displayed coordinates identify empirical maxima only.
    return " ".join(str(q).replace(" ","")+" "+
                    summary(pick(values,ch,q),pick(deletes,ch,q)) for q in modes[:3])


def show(label,state,f,w,out):
    cb = w.mean(axis=0)
    ess = cb.sum()**2/(cb@cb)
    print(f"\n{label} {state} clusters={len(cb)} weightESS={ess:.2f} "
          f"w_range=[{w.min():.6f},{w.max():.6f}]")
    modes = momenta()
    require(len(modes)==129,"unique k")
    for c,name in enumerate(("charge","longitudinal")):
        points = ((2,0),(0,2),(2,2),(2,14)) if not c else ((7,8),(8,7),(7,7),(7,9))
        print(name,"top3",ranking(out[0],c,modes))
        if label != "AB" or state != "bounded":
            print(name,"x, y, +diag, -diag"," ".join(
                summary(pick(out[0][0],c,q),pick(out[0][1],c,q)) for q in points))
            continue
        print(name,"connected top3",ranking(out[2],c,modes))
        if not c:
            print("charge axial top3",ranking(out[0],c,[q for q in modes if 0 in q]))
        for q in (*points,(8,8)):
            print(name,q,"S, coherent, connected",
                  " ".join(summary(pick(a,c,q),pick(j,c,q)) for a,j in out))
        x,y,d,e = points
        for which,pair in enumerate(out):
            if which==1:
                continue
            a,j = pair
            for q in (y,d,e,(8,8)):
                print(name,("S" if which==0 else "conn"),"contrast",x,"minus",q,
                      summary(pick(a,c,x)-pick(a,c,q),pick(j,c,x)-pick(j,c,q)))
            # Common 4-SE bands. Subtract the largest rival upper limit
            # from the lower limit of the stripe harmonic.
            std = err(j)
            scopes = {"full": modes}
            if not c:
                scopes["axes"] = [q for q in modes if 0 in q]
                scopes["central"] = [q for q in modes
                    if max(min(k,16-k) for k in q)<=4]
            for scope,domain in scopes.items():
                top = max(domain,key=lambda q:pick(a,c,q))
                low = pick(a,c,top)-4*pick(std,c,top)
                upper = max(pick(a,c,q)+4*pick(std,c,q) for q in domain if q!=top)
                print(name,("S" if which==0 else "conn"),scope,"band contrast",top,
                      f"{low-upper:.6f}")
        t = abs(pick(f,c,x))**2
        print(name,x,"A/B unweighted intensity Pearson r",
              f"{np.corrcoef(t)[0,1]:.6f}")


def save_grid(out,writer):
    keys = [f"{ch}_{measure}{suffix}" for ch in ("ch","z")
            for measure in ("S","coherent","connected") for suffix in ("","_se")]
    writer.writerow(["kx","ky",*keys])
    arrays = [a for full,deletes in out for a in (full,err(deletes))]
    for i in range(16):
        for j in range(16):
            writer.writerow([i,j]+[f"{a[c,i,j]:.9f}" for c in (0,1) for a in arrays])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, help="directory containing the four pinned files")
    p.add_argument("--grid",type=Path,help="new CSV of the bounded AB state at all momenta")
    args = p.parse_args()
    runs = load_runs(args.inputs)
    require(np.array_equal(runs['passA'][0],runs['passB'][0]),"same chain IDs")
    fourier = {name:fields(o) for name,(_,o,e) in runs.items()}
    print("Four files checked. C/X records only. Coordinates (kx,ky) in units of 2*pi/16.")
    print("Parentheses give one chain jackknife SE. No external energy input.")
    groups = (("AB",("passA","passB")),("A",("passA",)),("B",("passB",)),
              ("diag",("diag",)),("diag2",("diag2",)))
    for label,names in groups:
        f = np.stack([fourier[k] for k in names])
        e = np.stack([runs[k][2] for k in names])
        bounded = None
        for state in STATES:
            w = weights(e,state)
            out = spectra(f,w)
            show(label,state,f,w,out)
            if label!="AB":
                continue
            if state=="bounded":
                if args.grid:
                    with args.grid.open("x",encoding="ascii",newline="") as stream:
                        save_grid(out,csv.writer(stream,lineterminator="\n"))
                bounded = out[0]
            else:
                for c,q in enumerate(((2,0),(7,8))):
                    diff = [pick(b,c,q)-pick(a,c,q) for b,a in zip(bounded,out[0])]
                    print("paired S difference bounded minus",state,q,summary(*diff))
    print("\nPASS: archive format, spin counts, kinetic neighbors, potential energies,"
          " Fourier checks and chain alignment.")


if __name__=="__main__":
    main()
