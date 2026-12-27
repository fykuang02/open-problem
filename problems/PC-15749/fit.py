"""Finite-size extrapolations. Equal weight per length. Records independent."""
import numpy as np
d=np.vstack([np.loadtxt(n+'.txt') for n in ['strips','eight','nine']])
L=np.unique(d[:,0])
y=[];sd=[]
def se(v):
    return np.std(v,ddof=1)/np.sqrt(len(v))
print("L T n h se first_half second_half difference_se")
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
print("sizes powers intercept record_se time_ceiling rms_residual first_half second_half")
for lo,hi,orders in [(5,8,[1]),(6,8,[1]),(5,9,[1]),(6,9,[1]),(4,8,[1,2]),(4,9,[1,2]),(5,9,[.5]),(5,9,[2]),(4,8,[1,2])]:
    pick=(L>=lo)&(L<=hi)
    if lo==4 and hi==8 and 'once' in globals():pick &= L%2==0
    if lo==4 and hi==8:once=True
    ls=L[pick]
    mat=np.array([ls**(-k) for k in [0]+orders]).T
    inv=np.linalg.pinv(mat)
    row=inv[0]
    pars=inv@y[pick]
    rms=np.mean((mat@pars-y[pick])**2)**.5
    halves=row@np.array([d[d[:,0]==l,3:].mean(0) for l in ls])
    print(''.join(str(int(v)) for v in ls),orders,*("%.7f"%v for v in [
        pars[0],np.linalg.norm(row*sd[pick]),time_bound*abs(row).sum(),rms,*halves]))
