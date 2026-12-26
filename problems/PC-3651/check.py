import math
import numpy as np
from scipy.linalg import expm
I,X,Y,Z=np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])
pauli=[I,X,Y,Z]
P=[np.kron(a,b) for a in pauli for b in pauli]
def gate(eps,x=math.exp(-1)):
    rot=lambda v,a:expm(-0.5j*v*a)
    V=rot(math.pi-2*math.atan(x*x),Y)
    R=rot(2*math.atan(x),Y)@rot(-math.pi/2,Z)
    swap=np.eye(4)[:,[0,2,1,3]]
    W=-np.kron(I+X+Y,Y)
    return np.kron(V,R)@swap@expm(-0.25j*math.pi*P[15])@expm(1j*eps*W)
def folded(g):
    return np.array([[(np.trace(a@g@b@g.conj().T)/4).real for b in P] for a in P])
def transfer(g):
    Q=folded(g)
    return (np.kron(Q[:4],np.eye(4)) @ np.kron(np.eye(4), Q[:,::4]))
def eig(g):
    T=transfer(g)[1:,1:]
    z,R=np.linalg.eig(T)
    j=np.argmax(abs(z))
    ell=np.linalg.eig(T.T)
    left=ell[1][:,np.argmin(abs(ell[0]-z[j]))]
    right=R[:,j]
    return z[j].real,(right[7]*left[1]/(left@right)).real

def brute(n,g):
    # Pauli coefficients on the entire causal cone [1-n,n].
    Q=folded(g)
    op=np.zeros((4,)*(2*n))
    op[(0,)*(n-1)+(2,)+(0,)*n]=1
    for layer in range(n):
        for bond in range(-layer,layer+1,2):
            a=bond+n-1
            M=np.moveaxis(op,(a,a+1),(0,1))
            op=np.moveaxis((Q@M.reshape((16,-1))).reshape(op.shape),(0,1),(a,a+1))
    return op[(0,)*(2*n-3)+(2,0,0)]

def dual_error(g):
    reshaped=g.reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4)
    return np.linalg.norm(reshaped.conj().T@reshaped-np.eye(4))

def main():
    x=math.exp(-1)
    c=(1-x*x)/(1+x*x)
    h,s=-(1-x**4)/(1+x**4),2*x*x/(1+x**4)
    g=gate(0)
    assert dual_error(g)<1e-14 and dual_error(gate(.013))>.01
    spec=np.linalg.eigvals(transfer(g)[1:,1:])
    assert abs(spec[np.argmax(abs(spec))]-h)<1e-12
    assert abs(sorted(abs(spec))[-2]-c)<1e-12
    print(f'light-ray radius {c:.8f}   leading pair mode {h:.8f}')
    Q=folded(gate(0,1))
    for a in range(2):
        for b in range(2):
            for u in range(2):
                for v in range(2):
                    idx=lambda a,b:[0,3,1,2][2*(a%2)+b%2]
                    assert abs(Q[4*idx(v+a+u,u)+idx(b+u,a),4*idx(a,b)+idx(u,v)])>1-1e-12
    print('Clifford wire rule: all 16 Pauli pairs')
    for n in range(2,6):
        g=gate(.013)
        short=brute(n,g)
        assert abs(short-np.linalg.matrix_power(transfer(g),n-1)[8,2])<1e-12
        print(f'layers {n}: full cone and transfer {short:+.11f}')
    print(f'predicted slopes {(-2*s):+.8f} {(-4*s*s/h**2):+.8f}')
    for e in (.001,.0001,.00001):
        z,a=eig(gate(e))
        assert abs((z-h)/e+2*s)<7*e
        assert abs(a/e**2+4*s*s/h**2)<7*e
        print(f'epsilon {e:.5f}: (lambda-h)/epsilon {(z-h)/e:+.8f}  amplitude/epsilon^2 {a/e**2:+.8f}')
    # Quadratic log from local matrix derivatives and a reduced inverse.
    W=-np.kron(I+X+Y,Y)
    t=[]
    g=gate(0)
    for k in (1,2):
        def nested(b):
            for _ in range(k): b=1j*(W@b-b@W)
            return g@b@g.conj().T/math.factorial(k)
        t.append(np.array([[np.trace(a@nested(b)).real/4 for b in P] for a in P]))
    cols=[folded(g),*t]
    T=[sum(np.kron(cols[i][:4],np.eye(4))@np.kron(np.eye(4),cols[k-i][:,::4])
           for i in range(k+1)) for k in range(3)]
    q=np.eye(16)[:,10]
    p=np.outer(q,q)
    r=np.linalg.inv(h*np.eye(16)-T[0]+p)-p
    c1=(q@T[1]@q)/h
    c2=q@(T[2]+T[1]@r@T[1])@q/h-c1**2/2
    print(f'log coefficients {c1:.8f} {c2:.8f}')
    for N in (100,200,400):
        e=1/N
        z,a=eig(gate(e))
        ratio=math.exp((N**2-1)*(math.log(z/h)-c1*e-c2*e**2))*a/(-4*s*s/h**2*e**2)
        print(f'n={N**2}: exact pole / resummed {ratio:.7f}')

if __name__=="__main__": main()
