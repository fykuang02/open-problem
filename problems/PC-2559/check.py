"""Check b_1 with a symmetric stiffness difference and the free-end limit."""
import numpy as np
for omega in (.9, 1.8, 4.1):
    values = []
    for n in (12, 32, 64, 128):
        D = np.diff(np.eye(n), axis=0)
        K = .72*np.eye(n)+D.T@D
        v = np.diag(D@np.linalg.solve(K,D.T))
        P = D.T@(v[:,None]*D)
        z = 1j*omega
        A = K+(z*z+2*.37*z)*np.eye(n)
        g = np.linalg.solve(A,np.eye(n)[0])
        b1 = -3*z*(g@P@g)
        h = 1e-5
        fd = z*(np.linalg.inv(A+3*h*P)[0,0]-np.linalg.inv(A-3*h*P)[0,0])/(2*h)
        assert abs(fd-b1)<1e-7
        values.append(b1)
        print("omega %.1f sites %3d  b1 (%+.10f,%+.10f) error %.1e" %
              (omega,n,b1.real,b1.imag,abs(fd-b1)))
    assert abs(values[-1]-values[-2])<1e-10

# Verify the joint-limit coefficient on the harmonic side.
H = np.linalg.inv(K)
limit = 2*.37*(H@H)[0,0]
for omega in (.01,.001,.0001):
    z=1j*omega
    e=np.linalg.solve(K+(z*z+2*.37*z)*np.eye(n),np.eye(n)[0])
    got=(z*e[0]).real/(omega**2)
    assert abs(got-limit)<5*omega**2
    print("small omega %.4f scaled %.10f limit %.10f"%(omega,got,limit))
