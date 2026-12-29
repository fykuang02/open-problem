from itertools import product
import numpy as np
I=np.eye(2)
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
def P(v): return (I+np.einsum('a,aij->ij',v,pauli))/2
A=np.array([[1.,0,0],[1,2,0],[1,-2,3]])
a,b,c=A/np.linalg.norm(A,axis=1)[:,None]
for i,j in product((-1,1),repeat=2):
    u,w=i*a,j*c
    z=np.trace(P(w)@P(b)@P(u)@P(-b))
    assert abs(z.imag-w@np.cross(b,u)/4)<1e-14 and abs(z.imag)>.01
print('all overlap phases verified')
def test(schedule):
    X=[0]+[k+1 for k,v in enumerate(schedule) if 'A' in v]+[len(schedule)+1]
    Y=[0]+[k+1 for k,v in enumerate(schedule) if 'B' in v]+[len(schedule)+1]
    m,n=len(X)-1,len(Y)-1
    piv={}
    for i,j in product(range(m),range(n)):
        active=max(X[i],Y[j])<min(X[i+1],Y[j+1])
        x=(2**(i+1)-1 if active else 2**i)
        y=(2**(j+1)-1 if active else 2**j)<<m
        for k in range(2**(m+n)):
            row=sum(1<<(k^t) for t in (0,x,y,x^y))
            while row:
                h=row.bit_length()
                if h in piv: row^=piv[h]
                else:
                    piv[h]=row
                    break
    assert len(piv)==(2**m-1)*(2**n-1)
    print(schedule, 'binary rank',len(piv))
for s in ['A A B','A B A','B A A','AB A','A AB','A A','A B AB A B']:
    test(s.split())
