"""Finite strip data and contrasts. No infinite-width fit."""
import numpy as np
d=np.vstack([np.loadtxt(n+'.txt') for n in ['strips','eight','nine']])
L=np.unique(d[:,0])
y=[];sd=[]
def se(v):
    return np.std(v,ddof=1)/np.sqrt(len(v))
print("L T n scaled_score se first_half second_half difference_se")
for l in L:
    x=d[d[:,0]==l]
    assert np.all(x[:,1]==64*l*l) and np.all(x[:,2]==np.arange(len(x)))
    a,b=x[:,3:].T
    h=.5*(a+b)
    y.append(h.mean())
    sd.append(se(h))
    print(int(l),int(x[0,1]),len(x),*("%.7f"%v for v in [h.mean(),se(h),a.mean(),b.mean(),se(a-b)]))
y=np.array(y);sd=np.array(sd)
time_bound=np.log(2)/(128*np.pi)
print('time ceiling',time_bound)
print("L1 L2 score_change record_se")
for lo,hi in [(2,3),(3,4),(4,5),(5,6),(6,7),(7,8),(8,9),(5,8),(5,9)]:
    i,j=lo-2,hi-2
    diff=y[j]-y[i]
    print(lo,hi,'%.8f %.8f'%(diff,np.hypot(sd[i],sd[j])))
print("worst-case time bias on any difference",2*time_bound)
