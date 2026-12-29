"""Repeat L=8 with the same bonds, finer inverse-temperature spacing and independent seeds."""
import ea
import numpy as np
from pathlib import Path
def repeat():
    L=8
    beta=np.linspace(.25,1.25,21)
    slots=np.array([15,20])
    assert np.allclose(beta[slots],[1.,1.25])
    order,nbr,mask,pairs=ea.grid(L,4)
    out=[];swaps=[]
    for i in range(0,48,6):
        js=np.stack([ea.sample(L,4,720000+1000*L+s) for s in range(i,i+6)])
        a,b=ea.ensemble(np.repeat(js.reshape(-1,L**3,6),2,axis=0),order,nbr,pairs,1110000+L*1000+i*8,beta,slots,2048,4096)
        out.append(a.reshape(6,4,2,2,2,-1));swaps.append(b)
        print('Finer ladder L8, inner samples',i+6,'min swap %.4f'%b.min(),flush=True)
    np.savez_compressed(Path(__file__).with_name('ea8b.npz'),corr=np.concatenate(out),pairs=pairs,swap=np.concatenate(swaps),beta=beta)
if __name__=='__main__':repeat()
