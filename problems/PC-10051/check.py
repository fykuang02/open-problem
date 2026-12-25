"""Finite checks of the operator-interval functional and its sharp violation."""
import numpy as np
rng=np.random.default_rng(10051)
def rand(a,b):
 return rng.standard_normal((a,b))+1j*rng.standard_normal((a,b))
def iso(a,b):
 return np.linalg.qr(rand(a,b))[0]
def values(r,a):
 b=len(r)//a
 m=np.einsum('abad->bd',r.reshape(a,b,a,b))
 w,V=np.linalg.eigh(m);u=w>1e-11
 Z=(V[:,u]/np.sqrt(w[u]))@V[:,u].conj().T
 T=np.kron(np.eye(a),Z)
 x=T@r@T
 y=x.reshape(a,b,a,b).transpose(2,1,0,3).reshape(a*b,a*b)
 return np.array([np.linalg.eigvalsh(x).max(),np.max(np.abs(np.linalg.eigvalsh(y)))])
def state(a,b):
 x=rand(a*b,a*b); x=x@x.conj().T
 return x/np.trace(x)
for a in (2,3,4,8):
 I=np.eye(a*a)
 F=I.reshape(a,a,a,a).transpose(1,0,2,3).reshape(a*a,a*a)
 v=values((I+F)/(a*(a+1)),a)
 assert np.allclose(v,[2/(a+1),1])
 print('dimension',a,'lambda %.8f transpose %.8f gap %.8f'%(v[0],v[1],np.log2(v[1]/v[0])))
for _ in range(24):
 r=state(2,3)
 s=state(3,2)
 v=values(r,2)
 emb=np.kron(iso(4,2),iso(5,3))
 assert np.allclose(values(emb@r@emb.conj().T,4),v)
 prod=np.kron(r,s).reshape(2,3,3,2,2,3,3,2).transpose(0,2,1,3,4,6,5,7).reshape(36,36)
 assert np.allclose(values(prod,6),v*values(s,3))
 out=np.zeros((8,8),complex)
 for M in iso(12,3).reshape(3,4,3):
  for p in [.4,.6]:
   K=np.kron(iso(2,2),M)
   out+=p*K@r@K.conj().T
 assert np.all(values(out,2)<=v+1e-10)
print('24 isometry, tensor and instrument checks passed')
