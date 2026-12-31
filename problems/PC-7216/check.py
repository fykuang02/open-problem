import cmath
from math import log1p, pi
tau = 1e-4
for sign in [-1,1]:
    for x in range(7):
        T = [[int(j==x)*(int(i==x)+sign*int(i==(x+2)%7)) for j in range(7)] for i in range(7)]
        assert [[sum(T[i][k]*T[k][j] for k in range(7)) for j in range(7)] for i in range(7)] == T
def gap(m):
    return (cmath.exp(tau*m)-1)/tau+16
rc = (17+log1p(-16*tau)/tau)/2
assert abs(gap(-17+2*rc))<1e-10
print(f"finite-time closing r={rc:.10f}")
tests=0
for r,h in [(0.25,3),(1,3),(0.25,5)]:
    for v in [(1,),(-3,),(-2,3)]:
        for sign in [-1,1]:
            for j in range(len(v)):
                def det(t):
                    z = sign*cmath.exp(1j*t*v[j])
                    return gap(-20+h+r+r*z)*gap(-20-h+r+r*z.conjugate())
                p=[det(i*2*pi/512) for i in range(513)]
                w=sum(cmath.phase(y/x) for x,y in zip(p,p[1:]))/(2*pi)
                assert abs(w-(v[j] if r==1 else 0))<1e-8
                assert (p[0].real>0)==(sign==-1 if r==1 else h==3)
                tests+=1
print("sign and winding tests",tests)
