"""Integer enclosures. All arrays are signed 64-bit integers."""
import numpy as np

N, M, K, J = 2048, 10**8, 8, 4
assert 128*M*N*N < 2**63 and 10*M*M < 2**63
x = np.arange(N, dtype=np.int64)
X = x[None, :-1]
Z = X+1

def F(num, den):
    num = np.maximum(num, 0)
    return (M*num)//(num+den)

def scale(i, a, b):
    return F(a*i, b*(N-i))

def plus(u):
    return np.maximum(0,u)

def average(q):
    return np.sum(q, axis=1)//N

def up(u,v):
    return (u+v-1)//v

h = int(scale(x,1,2).sum()//N)
clear = h
discount = np.full(N,M,dtype=np.int64)
survive = np.full(N,M,dtype=np.int64)
weights = np.full(N,M,dtype=np.int64)
tail = np.zeros(N,dtype=np.int64)
for k in range(1,K+1):
    j, n = 2*k-1, 2*k+2
    clear_weight = (plus(scale(X, n-2, n-3)-scale(Z, n, n-1)-1)
                    + scale(X, 1, n))
    for lo in range(0,N,128):
        sl = slice(lo,lo+128)
        v = x[sl,None]
        r = x[None,:]
        c = F((j+1)*r*(N-v)-v*(N-r),j*(N-r)*(N-v))
        R = average(np.minimum(scale(r,1,2),c))
        if k<=J:
            discount[sl] -= survive[sl]*plus(h-R-up(M,N)-2)//M
            survive[sl] = survive[sl]*R//M
        if k==1:
            # Two-particle terminal piece with p>q and 0 <= 2q-p < a.
            prob = plus(scale(X,2,1)-np.maximum(scale(Z,1,1),
                    F(2*Z*(N-v)-v*(N-Z),(N-Z)*(N-v)))-1)
            tail[sl] += average(prob)
        weights[sl]=weights[sl]*R//M
    W = weights[1:][None,:]
    clear += int(average(clear_weight*W//M)[0])
    if k<=J:
        for lo in range(0,N,128):
            sl = slice(lo,lo+128)
            v = x[sl,None]
            A = plus(scale(X,n,n-1)-np.maximum(scale(Z,1,1),
                F(n*Z*(N-v)-v*(N-Z),(n-1)*(N-Z)*(N-v)))-1)
            B = plus(np.minimum(scale(X,1,1),F(X*(N-v)+(n-1)*v*(N-X),
                n*(N-X)*(N-v)))-scale(Z,1,n)-1)
            tail[sl] += average((A+B)*W//M)
assert 0<clear<M and np.min(discount)>0
b = M*(M+tail)//(M-clear)
assert np.max(b)<5*M
q = 0
for g,cost in zip(discount[::-1],b[::-1]):
    q += up(int(g)*max(0,M-int(cost)*q//M), M*N)
print("scale",M,"bins",N,"clear lower numerator",clear)
print("survival upper numerator",q,"denominator",M)
assert 5*q<2*M
