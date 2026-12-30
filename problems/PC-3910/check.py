import numpy as np
from math import pi

def trial(L,types,loads):
    b=L//12
    rng=np.random.default_rng(3910)
    x,y=np.indices((L,L))
    row=(y==0)|(y==L//2)
    phi=rng.uniform(0,pi,(L,L))
    phi[row]=np.where((x[row]%4==1)|(x[row]%4==2),-1,1)*pi/8
    Y=np.full((L,L),12.)
    Y[row]=np.where(x[row]%2,1.8,1.2)
    for h,r in enumerate((0,L//2)):
        Y[0,r]=.5
        if types[h]=='Q':
            for j,k in ((2,5),(L-2,L-7)):
                assert phi[j,r]==phi[k,r]
                Y[j,r],Y[k,r]=Y[k,r],Y[j,r]
    Z=rng.integers(0,2,(12,12))
    for e,j in zip(loads,(0,6)):Z[:,j],Z[:,j+1]=0,e
    u=np.zeros_like(Y)
    for i in (0,1):
        for j in (0,1):
            u+=np.sqrt(2)*b*Z[(x//b+i)%12,(y//b+j)%12]*(1-abs(x%b/b-i))*(1-abs(y%b/b-j))
    load=(np.roll(u,-1,axis=1)-u)*np.cos(2*phi)+(np.roll(u,-1,axis=0)-u)*np.sin(2*phi)
    assert np.max(abs(load))<=2.00001
    assert np.allclose(load[:,[0,L//2]],loads)
    g=Y-load+rng.uniform(-.005,.005,Y.shape)
    spent=np.zeros_like(row)
    def fire(i,j):
        spent[i,j]=True
        dx=(x-i+L//2)%L-L//2
        dy=(y-j+L//2)%L-L//2
        r2=dx*dx+dy*dy
        r2[i,j]=1
        phase=4*np.arctan2(dy,dx)-2*(phi+phi[i,j])
        g[:]-=(np.cos(phase)+np.random.default_rng(3911+i*L+j).uniform(-.002,.002,g.shape))/r2
    seeds=np.argwhere(g<=0)
    assert len(seeds)==sum(loads)
    for i,j in seeds:fire(i,j)
    while True:
        active=np.flatnonzero((g<=0)&(~spent))
        if not len(active):break
        fire(*np.unravel_index(rng.choice(active),g.shape))
    expected=np.zeros_like(row)
    for e,r,t in zip(loads,(0,L//2),types):
        if e:expected[:(L if t=='P' else 2),r]=True
    assert np.array_equal(expected,spent)
    print('L',L,types,loads,'released by row',spent[:,0].sum(),spent[:,L//2].sum())

L=264
assert 0.002*pi*pi/3+1.002*(4/L**2+2*pi/L)+.005<.04
assert 2*1.002*(1+pi)<8.995
for types in ('PP','PQ','QP'):
    for e in ((0,0),(0,1),(1,0),(1,1)):trial(L,types,e)
