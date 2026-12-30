"""Phase on the unique leading paired determinant, using exact transition contractions."""
from h9 import Lattice,np,orth,tr
from observe import measure
from run import dump,base

def split(l,w):
    q,_,z,_,_,norm=l.canonical(w)
    p=np.sum(q[:,:l.n]**2,axis=1)
    seq=np.sort(p.ravel())
    gap=seq[-l.m]-seq[-l.m-1]
    if gap<1e-7:raise ValueError("leading determinant is ambiguous")
    sel=p>(seq[-l.m]+seq[-l.m-1])/2
    v=q.copy()
    v[:,:l.n]*=sel[:,None,:]
    v[:,l.n:]*=(~sel[:,None,:])
    factor=np.where(sel,p,1-p)
    v/=np.sqrt(factor)[:,None,:]
    prob=np.prod(factor)/(norm/(2*len(z)-1))
    if np.linalg.norm(tr(v)@v-np.eye(l.n))>1e-8:raise ArithmeticError("orthogonality")
    return v,prob,gap

def coefficients(l,w):
    v,p,gap=split(l,w)
    ref,r=measure(l,v,reference=v)
    trans,t=measure(l,w,reference=v)
    diff=max(np.max(abs(t[k]-r[k])) for k in ("Ga","Gb","normal"))
    if diff>1e-10:raise ArithmeticError("changed G")
    slope={k:2*p*(ref[k]-trans[k]) for k in ("e","kin","d","Q","P","S_str","N_ch","Sz_str")}
    # <H^2>/V, centred at the original energy later
    slope['second']=2*p*(ref['variance']-trans['variance']+l.v*(ref['e']**2-trans['e']**2))
    return slope,dict(p=p,gap=gap,G_check=diff,e_phi=ref["e"],e_x=trans["e"])

def analyze(tag="main"):
    import csv
    folder=base/tag
    with (folder/'measurements.csv').open(encoding='utf-8') as inp:
        rows=list(csv.DictReader(inp))
    results=[]
    l=Lattice()
    for row in rows:
        if row["start"]!="both":continue
        i=int(row["i"])
        srow=next(x for x in rows if x["i"]==row["i"] and x["start"]=="stripe")
        es=float(srow["e"])
        c={k:float(row[k]) for k in ("e","variance","Q","kin","d","P","S_str","N_ch","Sz_str")}
        w=np.load(folder/f"both{i}.npy")
        slope,info=coefficients(l,w)
        d=slope["e"]
        x=(es-c["e"])/d
        out=dict(i=i,**info,e_stripe=es,delta=c["e"]-es,delta0=c["e"]+d-es,
                 xcross=x,angle=float(np.arccos(1-x)) if 0<x<2 else "",
                 Qcross=c["Q"]+x*slope["Q"] if 0<x<2 else "")
        out.update(c)
        out.update({"slope_"+k:v for k,v in slope.items()})
        for key,a in (("dephased",1.),("flipped",2.)):
            for k in c:
                if k=="variance":
                    out[f"{key}_variance"]=c[k]+a*slope["second"]-l.v*((c["e"]+a*d)**2-c["e"]**2)
                else:out[f"{key}_{k}"]=c[k]+a*slope[k]
        results.append(out)
        print(tag,i,*[k+"="+str(round(float(out[k]),10)) for k in ("p","e_phi","delta","delta0","dephased_Q","xcross")])
    dump(folder/'phase.csv',results)
if __name__=="__main__":
    import sys
    for tag in sys.argv[1:] or ["main"]:analyze(tag)
