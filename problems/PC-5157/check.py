import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from math import sin,cos,pi

# Bloch-vector block, reset to maximally mixed and anisotropic noise.
L=np.array([[-1.4,-.8,0],[.8,-1.4,0],[0,0,-1.]])
K=np.array([[0.,0,0],[0,0,-1],[0,1,0]])
def test(T,c):
    def rhs(s,y):
        F=sin(2*pi*s)-c*sin(4*pi*s)
        G=2*pi*cos(2*pi*s)-c*4*pi*cos(4*pi*s)
        U=expm(T*F*K)
        return np.r_[(T*(L+G*K)@y[:9].reshape(3,3)).ravel(),(U.T@L@U).ravel()]
    a=solve_ivp(rhs,(0,1),np.r_[np.eye(3).ravel(),np.zeros(9)],method='DOP853',rtol=5e-14,atol=5e-15,max_step=1/80)
    assert a.success
    P,D=a.y[:,-1].reshape(2,3,3)
    return np.linalg.norm(P-expm(T*D),2)
for c,p in [(2,5),(0,3)]:
    e=[test(T,c) for T in (.08,.04,.02)]
    orders=np.log2(np.array(e[:-1])/e[1:])
    print('sine coefficient',c,'orders',*(round(o,2) for o in orders))
    assert abs(orders[-1]-p)<0.15
