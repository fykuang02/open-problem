"""Physical time calculation and independent space propagation for qubits."""
import itertools,numpy as np
X=np.array([[0.,1.],[1.,0.]])
I=np.eye(2)
S=np.zeros((4,4));D=S.copy()
for a,b in itertools.product(range(2),repeat=2):
    S[2*b+a,2*a+b]=1
    D[2*(a^b)+a,2*a+b]=1
u=np.eye(2).reshape(4)
M=np.outer(u,u)
for G in S,D,M:
    R=G.reshape(2,2,2,2).transpose(3,1,2,0).reshape(4,4)
    assert np.array_equal(R.T@R,np.eye(4))
    assert np.array_equal(R,np.eye(4) if G is M else G)
def physical(entangle):
    L=9
    # Propagate input signs |+>, |-> through U on each of 2^8 inputs.
    v=np.eye(2**L).reshape((2,)*L+(-1,))
    for t in range(4):
        for j in range(t%2,L-1,2):
            op=M if (j,t) in {(3,3),(4,0)} else D if entangle and (j,t) in {(2,2),(5,1)} else S
            w=np.moveaxis(v,[j,j+1],[0,1])
            v=np.moveaxis((op@w.reshape(4,-1)).reshape(w.shape),[0,1],[j,j+1])
    U=v.reshape(2**L,-1)
    a=U[:,:256]+U[:,256:]
    return ((a*a).sum()/2**(L+1),(a*a[np.arange(2**L)^1]).sum()/2**(L+1))
def spatial(entangle):
    w=[1,0,0,0,0]
    for j in range(8):
        for t in range(j%2,4,2):
            if (j,t) in {(3,3),(4,0)}:continue
            a,b=w[t:t+2]
            w[t:t+2]=[b^(a if entangle and (j,t) in {(2,2),(5,1)} else 0),a]
        if j%2==0 and w[0]:return 0.
        if j%2==1 and w[4]:return .5 if j==7 and not any(w[1:4]) else 0.
    return 0.
for entangle in (False,True):
    z,c=physical(entangle)
    print('entangling',entangle,'identity insertion',z,'time',c,'space',spatial(entangle))
    assert z==.5 and c==spatial(entangle)==(.5 if entangle else 0.)
def layer(w,start,gate=-1,reverse=False):
    for i in range(start,len(w)-1,2):
        a,b=w[i:i+2]
        if i==gate:
            if reverse:a^=b
            else:b^=a
        w[i:i+2]=b,a
def fan(m,mask):
    a=[1]+[0]*(m-1)
    gates=[]
    for t in range(2*m):
        g=t if t<m-1 and mask>>(t+1)&1 else -1
        layer(a,t%2,g)
        gates.append((t%2,g))
    # Bits of mask index crossing times, not the initial order of partners.
    assert a[0]==1 and sum(a)==mask.bit_count()
    return a,gates
for m in range(2,8):
    vs=[fan(m,x) for x in range(1,1<<m,2)]
    for i,(w,_) in enumerate(vs):
        for j,(_,gates) in enumerate(vs):
            z=w.copy()
            for start,g in reversed(gates):layer(z,start,g,True)
            assert (z==[1]+[0]*(m-1))==(i==j)
    print('internal wires',m,'identity submatrix size',len(vs))
