import numpy as np
from itertools import product
rng = np.random.default_rng(5133)
def gate():
    a = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4))
    return np.linalg.qr(a)[0]
k = np.kron
layers = [k(gate(),gate()), k(np.eye(2),k(gate(),np.eye(2))), k(gate(),gate())]
def reset(r, i):
    v = r.reshape([2]*8)
    b = np.trace(v,axis1=i,axis2=i+4)
    z = np.tensordot(np.eye(2)/2,b,axes=0)
    return np.moveaxis(z,(0,1),(i,i+4)).reshape(16,16)
p = .39
mu = p/(4-3*p)
bits = np.array(list(product([0,1], repeat=8)))
w = np.prod(np.where(bits,p,1-p),axis=1)
def table(x):
    r = np.zeros((16,16),complex)
    r[0,0] = 1
    for t,u in enumerate(layers):
        r = u @ r @ u.conj().T
        for j in range(4):
            if t == 2:
                r = (1-p)*r+p*reset(r,j)
            elif x[4*t+j]:
                r = reset(r,j)
    return r.diagonal().real.reshape(2,4,2)
law = np.array([table(x) for x in bits])
joint = np.einsum('i,iabc->abc',w,law)
denom = joint.sum(axis=(0,2))
err = abs(joint - joint.sum(axis=2,keepdims=True)*joint.sum(axis=0,keepdims=True)
          /denom[None,:,None]).sum()
post = w[:,None]*law.sum(axis=(1,3))/denom
assert np.allclose(post.sum(axis=0),1)
bothcut = bits[:,None,:]*bits[None,:,:]
# Paths pass through the central gate. Either occurrence of each side suffices.
connect = ((bothcut[:,:,[1,5]]==0).any(axis=2) &
           (bothcut[:,:,[2,6]]==0).any(axis=2))
W = (post*denom) @ post.T
pr = W[connect].sum()
path = W[(bothcut[:,:,[1,6]]==0).all(axis=2)].sum()
minimum = 1
for j in range(8):
    ix = np.flatnonzero(bits[:,j]==0)
    a = post[ix]
    b = post[ix+2**(7-j)]
    minimum = min(minimum,(b/(a+b)).min())
assert err <= 2*pr+1e-12 and path <= (1-p*mu)**2+1e-12 and minimum >= mu-1e-12
print("L1, double connection bound: %.9f %.9f"%(err,2*pr))
print("fixed path, upper bound: %.9f %.9f"%(path,(1-p*mu)**2))
print("min posterior cut, lower bound: %.9f %.9f"%(minimum,mu))
