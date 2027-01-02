"""Independent line-current calculation. Lengths in angstroms."""
import numpy as np
from math import pi,sin,cos,degrees,atan,sqrt
from itertools import product

a,c=2*pi/1.62,2*pi/.66
A,H=a/2,2.78
eye=np.eye(3)
def amp(loops,q):
    j=np.zeros(3,complex)
    for w,tri in loops:
        for u,v in zip(tri,tri[1:]+tri[:1]):
            j+=w*(v-u)*np.exp(.5j*q@(u+v))*np.sinc(q@(v-u)/(2*pi))
    assert abs(q@j)<1e-10
    return -1j*np.cross(q,j)/(q@q)
def tri(i,j,s,t,w):
    x,y=(A,A,H)[i],(A,A,H)[j]
    return (s*t*w,[0*eye[0],s*x*eye[i],t*y*eye[j]])
def funcs(z):
    if abs(z)<1e-13: return 1.,0.
    return pi**2*sin(z)/(z*(pi**2-z**2)),(2-pi**2*(1+cos(z))/(pi**2-z**2))/z
def q(h,l):
    return 1.62*h*eye[0]+.66*l*eye[2]
rng=np.random.default_rng(219)
for case in range(100):
    u,v,b,d,e,f,g=rng.normal(size=7)
    net=[]
    for s,t in product((-1,1),repeat=2):
        net.extend((tri(0,1,s,t,u*s+v*t+b*s*t),tri(2,0,t,s,d*s+e*s*t),tri(1,2,s,t,f*s+g*s*t)))
    assert np.linalg.norm(amp(net,q(0,3)))<1e-11
    for l in range(-4,5):
        F,G=funcs(.66*H*l)
        Q=q(1,l)
        raw=(4j*A*A*u*eye[2]+4*A*H*(1j*d*F-e*G)*eye[1])/pi
        assert np.linalg.norm(amp(net,Q)-(raw-Q*(Q@raw)/(Q@Q)))<1e-10
    face=[]
    for i,j,k in product((-1,1),repeat=3):
        w=u*i*j+v*j*k+f*i*k+d*i*j*k
        face.append((i*j*k*w,[A*i*eye[0],A*j*eye[1],H*k*eye[2]]))
    for l in (1,2,3):
        z=.66*H*l
        scale=pi*H/A*(z-sin(z))/z**2
        assert np.linalg.norm(amp(face,q(0,l))[:2]-scale*np.array([amp(face,q(1,0))[2],amp(face,1.62*eye[1])[2]]))<1e-10
print("100 networks per geometry, direct edge transforms passed.")
for l in (1,2,3):
    z=.66*H*l
    F,G=funcs(z)
    scale=pi*H/A*(z-sin(z))/z**2
    print("L, axis coefficient, F^2, G^2, ratio factor",l,round(scale**2,6),round(F**2,6),round(G**2,6),round(F**2*(1+(.66*l/1.62)**2),6))
print("UD71 squared inputs, effective angle and amplitude ratio")
for mab2,mc2 in ((.58,.20),(.68,.24)):
    print(mab2,mc2,round(degrees(atan(sqrt(mab2/mc2))),4),round(A/H*sqrt(mab2/(2*mc2)),5),round(A/H*sqrt(mab2/mc2),5))
