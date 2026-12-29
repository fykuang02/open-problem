import numpy as np
from math import pi
def trial(L,swap,seed):
    rng=np.random.default_rng(seed)
    x,y=np.indices((L,L))
    row=(y==0)|(y==L//2)
    phi=rng.uniform(0,pi,(L,L))
    phi[row]=np.where((x[row]%4==1)|(x[row]%4==2),-1,1)*pi/8+(y[row]>0)*pi/2
    drive=2*np.cos(2*pi*(y-L/6)/L)
    loading=drive*np.cos(2*phi)
    assert np.allclose(loading[row],1/np.sqrt(2))
    g=np.full((L,L),9.)
    g[row]=np.where(x[row]%2,.8,.2)
    a,b=(0,L//2) if not swap else (L//2,0)
    g+=rng.uniform(-.005,.005,g.shape)
    for j,k in ((2,5),(L-2,L-7)):
        assert phi[j,b]==phi[k,b]
        g[j,b],g[k,b]=g[k,b],g[j,b]
    spent=np.zeros_like(row)
    def fire(i,j):
        spent[i,j]=True
        dx=(x-i+L//2)%L-L//2
        dy=(y-j+L//2)%L-L//2
        r2=dx*dx+dy*dy
        r2[i,j]=1
        phase=4*np.arctan2(dy,dx)-2*(phi+phi[i,j])
        g[:]-=(np.cos(phase)+np.random.default_rng(seed+1+i*L+j).uniform(-.002,.002,g.shape))/r2
    g[0,0]=g[0,L//2]=0  # simultaneous trigger at zero gap
    fire(0,0)
    fire(0,L//2)
    while True:
        active=np.flatnonzero((g<=0)&(~spent))
        if not len(active):break
        fire(*np.unravel_index(rng.choice(active),g.shape))
    assert np.array_equal(spent,(y==a)|((y==b)&(x<2)))
    print('L',L,'spanning y',a,'two-site arrest y',b,'released',spent.sum())
L=264
assert 0.002*pi*pi/3+1.002*(4/L**2+2*pi/L)+.005<.04
assert 2*1.002*(1+pi)<8.995
for swap in (False,True):
    trial(L,swap,3910)
