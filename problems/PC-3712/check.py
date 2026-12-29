"""Periodic logarithmic slopes. Compare quasi-derivative and delta jump matrices."""
from math import sin,cos,pi,exp,isclose

def mul(A,B):
    a,b,c,d=A
    u,v,w,z=B
    return a*u+b*w,a*v+b*z,c*u+d*w,c*v+d*z
def cell(b,L,k):
    E=k*k+b*b
    x=cos(k*L)
    y=sin(k*L)/k
    return x+b*y,y,-E*y,x-b*y
def free(L,k):
    return cos(k*L),sin(k*L)/k,-k*sin(k*L),cos(k*L)
def jump(delta):
    return 1,0,delta,1
def tr(A):
    return A[0]+A[3]
for a in [.25,1.,3.]:
    for k in [pi/3,pi/2,pi,2*pi/3,1.31]:
        A=mul(cell(-a,2,k),cell(a,1,k))
        B=mul(jump(2*a),mul(free(2,k),mul(jump(-2*a),free(1,k))))
        closed=2*cos(3*k)-4*a*a*sin(k)*sin(2*k)/k**2
        assert isclose(A[0]*A[3]-A[1]*A[2],1,abs_tol=1e-11)
        assert abs(tr(A)-closed)+abs(tr(B)-closed)<1e-11
        if k==pi/3:
            assert tr(A)<-2
            print('a',a,'gap point %.8f trace %.8f'%(k*k+a*a,tr(A)))
        if k==pi/2:
            assert abs(tr(A))<1.e-11
            print('a',a,'interior band point %.8f'%(k*k+a*a))
        if k==pi:
            assert abs(tr(A)+2)<1.e-11
