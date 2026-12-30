"""Deterministic effort-matched comparison. No stochastic samples are used."""
from h9 import Lattice,np,orth,proj,tr
from observe import measure
from pathlib import Path
import csv,json,sys

starts={"stripe":(3.,-.6,0.),"d":(0.,0.,.06),"both":(3.,-.6,.25)}
base=Path(__file__).resolve().parent
def dump(file,rows):
    with file.open('w',encoding='utf-8',newline='') as out:
        wr=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)

def execute(name,step=.06,n1=12,n2=48,release=True,source=starts,monitor=(0,12,15,16,17,20,36,60)):
    out=base/name
    out.mkdir(exist_ok=True)
    l=Lattice()
    history=[]; stats=[]; maps=[]
    for tag,p in source.items():
        w,mu=l.start(*p)
        for i in range(n1+n2+1):
            e,g,norm=l.gradient(w)
            level=2 if i>=n1 and release else 1
            v,gnorm=l.step(w,g,level,step)
            history.append(dict(start=tag,i=i,e=e/l.v,norm=norm/(l.v+1),gnorm=float(np.linalg.norm(g)),direction=gnorm,
                                level=level if i<n1+n2 else 0,mu=mu,dt=step))
            if i in monitor:
                info,m=measure(l,w)
                assert abs(info['e']-e/l.v)<2e-10
                print(tag,i,*[k+'=%.10g'%info[k] for k in ('e','variance','Q','S_str','N_ch','prob')],flush=True)
                np.save(out/f"{tag}{i}.npy",w)
                stats.append(dict(start=tag,i=i,**info))
                for x in range(l.L):
                    for y in range(l.L):
                        maps.append(dict(start=tag,i=i,nx=x,ny=y,**{key:m[key][x,y] for key in ("charge","spin","longitudinal","raw","connected")}))
                dump(out/'measurements.csv',stats)
                dump(out/'momenta.csv',maps)
            w=v
        dump(out/'history.csv',history)
    return history,stats

if __name__=="__main__":
    if sys.argv[1:] in ([],["main"]):
        execute("main")
    elif sys.argv[1:]==["restricted"]:
        execute("restricted",release=False,monitor=(12,16,36,60))
    elif sys.argv[1:]==["half"]:
        execute("half",step=.03,n1=24,n2=96,monitor=(24,30,32,34,72,120))
    elif sys.argv[1:]==["full"]:
        execute("full",n1=0,n2=60,monitor=(0,12,16,36,60))
    else:
        raise ValueError("main | restricted | half | full")
