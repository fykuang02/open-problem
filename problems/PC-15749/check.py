import numpy as np
from itertools import product
rng = np.random.default_rng(15749)
def gate():
    a = rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    return np.linalg.qr(a)[0]
us = [gate() for _ in range(3)]
def phase(a,b):
    return np.diag([1,(-1)**b,(-1)**a,(-1)**(a+b)])
def bits(a):return a//2,a%2
law = np.zeros((4,4,16))
for x,y in product(range(4),repeat=2):
    for j,(a,b,c) in enumerate(product(range(2),range(2),range(4))):
        z = np.eye(4)/4
        for t,i in enumerate([2*a+b,0,c]):
            k = np.arange(4)
            mask = [(k==i),(k>=0),(k==i)][t]
            h = np.diag(mask) @ us[t]
            if t<2: h = phase(bits(x)[t],bits(y)[t]) @ h
            z = h@z@h.conj().T
        law[x,y,j] = np.trace(z).real
assert np.allclose(law.sum(axis=2),1)
def H(z):
    q = z[z>0]
    return -(q*np.log(q)).sum()
# Known phase twists act transitively on each hidden string.
Hff = np.mean([H(v) for v in law.reshape(-1,16)])
Haa = H(law.mean(axis=(0,1)))
Hfa = np.mean([H(v) for v in law.mean(axis=1)])
Haf = np.mean([H(v) for v in law.mean(axis=0)])
joint = law/16
cm = 0.
for k in range(16):
    z = joint[:,:,k]
    q = z/z.sum()
    cm += z.sum()*(H(q.sum(axis=0))+H(q.sum(axis=1))-H(q))
def contrib(z):
    # H(current bit | prefix and other variables), averaged by their masses.
    return sum(row.sum()*H(row/row.sum()) for row in z if row.sum()>0)
parts=[]
for j in [0,1]:
    left = joint.reshape(2**j,2,-1,4,16).sum(axis=2)
    a = contrib(left.sum(axis=2).transpose(0,2,1).reshape(-1,2))
    b = contrib(left.transpose(0,2,3,1).reshape(-1,2))
    parts.append(a-b)
parts.append(0.)  # final phase bits are unobservable
assert cm>1e-8 and abs(sum(parts)-cm)<1e-12
assert abs(cm-Hfa-Haf+Haa+Hff)<1e-12
print("I(X;Y|M) %.10f  entropy contrast %.10f"%(cm,Hfa+Haf-Haa-Hff))
print("single bit average %.10f  CMI/T %.10f"%(np.mean(parts),cm/3))
