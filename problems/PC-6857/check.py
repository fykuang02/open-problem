"""Noisy stationary density covariance via a rational dual certificate."""
from fractions import Fraction as Q
import numpy as np
from scipy.sparse import csc_matrix, kron, eye
from scipy.sparse.linalg import splu
n=5
d=2**n
I=np.eye(d,dtype=np.int64)
def fermion(j):
    a=0*I
    for s in range(d):
        if s>>j&1:
            a[s^(1<<j),s]=(-1)**((s%2**j).bit_count())
    return a
a=list(map(fermion,range(n)))
N=[x.T@x for x in a]
# Twice H at h=1/4, gamma=U=1/2, including the h.c. of the interaction.
H2=sum(N)
for j in range(n-1):
    v=2*a[j]@a[j+1].T+a[j]@a[j+1]+N[j]@N[j+1]
    H2+=v+v.T
loss=[a[0],a[-1]]
noise=a+[t.T for t in a]
def D2(mat):
    # Twice the Heisenberg dissipator in column stacking.
    m=csc_matrix(mat)
    r=m.T@m
    return 2*kron(m.T,m.T)-kron(eye(d),r)-kron(r.T,eye(d))
K=csc_matrix(H2)
L2=(1j*(kron(eye(d),K)-kron(K.T,eye(d)))+sum(map(D2,loss))).tocsc()
# Solve with L0* F + <trace F> I = O, so <trace F> estimates O.
idx=np.arange(d)*(d+1)
L2=L2.tolil()
for i in idx:
    for j in idx:L2[i,j]+=2/d
N2=sum(map(D2,noise)).tocsc()
L2=L2.tocsc()
def delta2(Y,ops):
    return sum(2*m.T@Y@m-m.T@m@Y-Y@m.T@m for m in ops)
def bound(X,Y):
    return int(np.max((np.abs(X)+np.abs(Y)).sum(axis=1)))
def fit(O,lu,delta):
    F=lu.solve((2*O).astype(complex).ravel('F')).reshape((d,d),order='F')
    F=(F+F.conj().T)/2
    den=2**32
    R=np.rint(den*F.real).astype(np.int64)
    J=np.rint(den*F.imag).astype(np.int64)
    c=round(float(F.trace().real/d)*den)
    # Every jump is a partial permutation. H2 entries are at most 16.
    assert max(abs(c),np.abs(R).max(),np.abs(J).max())<2**40
    assert (R.T==R).all() and (J.T==-J).all()
    assert np.abs(H2).max()<=16 and np.abs(H2).sum(axis=1).max()<=24
    # 2 den times (L0* F + c/den - O).
    X=delta2(R,loss)-(H2@J-J@H2)+2*(c*I-den*O)
    Y=delta2(J,loss)+(H2@R-R@H2)
    m,b=delta.numerator,delta.denominator
    assert 0<=m<=1 and 1<=b<=200
    X=b*X+m*delta2(R,noise)
    Y=b*Y+m*delta2(J,noise)
    err=Q(bound(X,Y),2*den*b)
    scale=Q(bound(delta2(R,noise),delta2(J,noise)),2*den)
    assert err<Q(1,10**6)
    print('center, residual, noise coefficient',Q(c,den),err,scale)
    return Q(c,den),err,scale
x,y=N[1],N[3]
for delta in (Q(0),Q(1,200),Q(1,100)):
    lu=splu((L2+float(delta)*N2).tocsc())
    u,v,w=[fit(O,lu,delta) for O in (x,y,x@y)]
    assert 0<=v[0]<=1
    center=w[0]-u[0]*v[0]
    err=u[1]+v[1]+w[1]
    slope=u[2]+v[2]+w[2]
    print('covariance center',center,'residual',err,'slope',slope)
    print('delta',delta,'outward bounds x 10^8',((center-err)*10**8)//1,-((-(center+err)*10**8)//1))
