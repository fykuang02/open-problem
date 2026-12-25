"""Discrete collision-form algebra only. Frequencies and velocity parity are specified independently."""
import numpy as np
w=np.repeat(np.arange(1.,5.),2)
v=np.tile([-1.,1.],4)
psi=np.stack([np.ones(8),w],axis=1)
# Two-to-two conservation of energy. No momentum constraint in this toy check.
q=np.array([(i,j,k,l) for i in range(8) for j in range(i,8)
            for k in range(8) for l in range(k,8)
            if w[i]+w[j]==w[k]+w[l] and (i,j)<(k,l)])
E=np.eye(8)
D=E[q[:,0]]+E[q[:,1]]-E[q[:,2]]-E[q[:,3]]
assert np.linalg.matrix_rank(D)==6 and np.max(abs(D@psi))==0
def neg(f):
    return D.T@(np.prod(f[q],axis=1)[:,None]*D)/4
def C(f):return neg(f)@(1/f)
for beta in (.3,-.09):
    F=1/(1+beta*w)
    G=neg(F)
    H=G/F[:,None]/F[None,:]
    assert np.linalg.norm(C(F))<1.e-10
    U=(v*F)[:,None]*psi
    K=U.T@np.linalg.pinv(H)@U
    R=-np.linalg.pinv(G)@(F[:,None]*U)
    assert np.linalg.norm(K+U.T@(F[:,None]*R))<1.e-10
    assert min(np.linalg.eigvalsh(K))>0
    for s,h in [(1.,.01),(.1,.01),(.01,.1)]:
        r=R[:,0]
        f=1/(1/F+s*h*r)
        assert np.linalg.norm(C(f)/(s*h)-neg(f)@r)<1.e-8
        assert np.linalg.norm(psi.T@(v*(f-F)/(s*h))+psi.T@(v*f*F*r))<1.e-9
    print("beta",beta,"eig(K)",*[round(x,7) for x in np.linalg.eigvalsh(K)])
print("kernel, parity, inverse variables and both response solves passed")
