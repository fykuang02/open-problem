"""A post hoc one-hop balance diagnostic. See SPECTRA16.md for the identity."""
import argparse
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))

import numpy as np
from archive16 import FILES, N, _read, _parse, require, weights
from spectra16 import fields, ratio, err


MODES = [(0,2,0),(0,0,2),(1,7,8),(1,8,7)]


def observe(occ,e):
    f = fields(occ)
    w = weights(e)
    intensity = np.column_stack([abs(f[:,c,i,j])**2 for c,i,j in MODES])
    return np.column_stack((w,w[:,None]*intensity))


def check(name,path):
    lines = _read(name,path)
    ids,occ,e = _parse(name,path,lines=lines)
    hops = []
    for line in lines:
        row = line.split()
        if row[0]=="X":
            z, k = float(row[5]), int(row[8])
        elif row[0]=="N":
            z1 = float(row[8])
            require(min(z,z1)>0,"Z")
            hops.append((int(row[1])-ids[0], *map(int,row[2:5]),
                         float(row[6]), z/(z+z1)/k))
    a = np.array(hops)
    t,spin,src,dst = a[:,:4].astype(int).T
    ey,step = a[:,4:].T
    require(np.all(np.bincount(t,step,minlength=N)<1),"mixture")
    y = occ[t].reshape(len(t),2,256)
    y[np.arange(len(t)),spin,src] = 0
    y[np.arange(len(t)),spin,dst] = 1
    require(np.all(y.sum(2)==112),"number in proposals")
    old = observe(occ,e)
    new = observe(y.reshape(len(t),2,16,16),ey)
    mix = old.copy()
    np.add.at(mix,t,step[:,None]*(new-old[t]))
    return np.stack((old,mix))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,help="directory containing the four pinned files")
    inputs = p.parse_args().inputs
    runs = {name:check(name,inputs) for name in FILES}
    print("Bounded state, raw strengths. Mixture minus original ratio. One SE, paired by chain.")
    for label,data in (("AB",(runs["passA"]+runs["passB"])/2),
                       ("diag",runs["diag"]),("diag2",runs["diag2"])):
        (v,j),(v1,j1) = [ratio(g[:,1:],g[:,0]) for g in data]
        for (c,i,h),a,d,se in zip(MODES,v,v1-v,err(j1-j)):
            print(f"{label:5} {('charge','spin')[c]:6} ({i},{h}) S={a:.7f} "
                  f"shift={d:+.7f} ({se:.7f}) z={d/se:+.2f}")


if __name__=="__main__":
    main()
