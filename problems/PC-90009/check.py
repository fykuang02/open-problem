"""Check the reduced polynomial and the limiting stability margin. Requires NumPy."""
import numpy as np
from numpy.linalg import det
from math import sqrt, pi, cos
q=.4
s=.3
k=1/(2*s)
om=sqrt((1-q)*q)/k
for L in (2,3,5,8):
    S=np.eye(L,k=1); I=np.eye(L)
    for C in (om**3, 4*om**3):
        limit=1/k-cos(pi/L)*om**1.5/(sqrt(2*C)*k)
        predicted=[]
        for t in (.04,.02,.01,.005):
            M=C/t**5; x=k*t; y=sqrt(1-x*x)
            b=1-q-2*t; a=1-b; c=min(a,b); D=b-c+q+2*t
            Q=np.array([[x,y*y,-x*y],[0,x,y],[y,-x*y,x*x]])
            assert np.linalg.norm(Q.T@Q-np.eye(3))<1.e-14
            # Multiply the reduced polynomial by u. Its leading coefficient is scalar.
            E=[t*t*I+a*b*S@S.T-a*D*S-a*c*S@S,
               -t*t*x*x/M*I-2*t*x*I-a*b*x*x/M*S@S.T
               +a*(D*x*x/M+y*y)*S+a*c*x*x/M*S@S,
               (2*t*x/M+x*x+D*y*y/M)*I+y*y/M*(c*S-b*S.T),
               -I/M]
            w=.6+.3j
            u=1-w*x*x/M
            P=t-w*x*(1-w/M)/u
            h=w*w*y*y/(M*u)
            V=(D-w*y*y/u)*I+c*S-b*S.T
            H=(P**2*I-(a*S-h*I)@V)*u
            assert np.linalg.norm(H-sum(w**j*A for j,A in enumerate(E)))<1.e-12
            # Rescale by z=t*w and by a spatial diagonal similarity.
            rho=t*t*sqrt(b*om/(a*C))
            R=np.power(rho,np.arange(L)[None,:]-np.arange(L)[:,None])
            Z=np.zeros_like(I)
            A=np.block([[Z,I,Z],[Z,Z,I],[M*t**3*E[0]*R,M*t**2*E[1]*R,M*t*E[2]*R]])
            predicted.append(min(np.linalg.eigvals(A).real)/t)
        print("L",L,"C/Omega^3",round(C/om**3),"expect",round(limit,5),
              "observed",*[round(v,5) for v in predicted])
        assert abs(predicted[-1]-limit)<.025
