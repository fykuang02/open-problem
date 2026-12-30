"""Freeze dyadic coefficients for a separate interval check. No change to optimization files."""
from h9 import Lattice,np
from pathlib import Path
from sys import argv
base=Path(__file__).resolve().parent
B=1<<53

def freeze(target):
    target.mkdir(exist_ok=True)
    l=Lattice()
    for tag in ("d","both","stripe"):
        for i in (12,15,16,60):
            w=np.load(base/"main"/f"{tag}{i}.npy")
            q=l.canonical(w)[0]
            for k in (1,3,5):q[k+1]=q[k]
            if tag=="stripe":
                up=np.sum(q[:,:l.n]**2,axis=1)>.5
                if int(up.sum())!=112:raise ArithmeticError("wrong occupation")
                q[:,:l.n]*=up[:,None,:]
                q[:,l.n:]*=(~up[:,None,:])
            a=np.rint(B*q).astype(np.int64)
            np.savez_compressed(target/f"{tag}{i}.npz",q=a)

if __name__=="__main__":freeze(base/(argv[1] if len(argv)>1 else "fresh"))
