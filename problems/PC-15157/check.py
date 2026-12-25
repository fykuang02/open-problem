"""Symbolic local scattering and two physical three-collision flights."""
import sympy as S
from mpmath import mp

# Work directly with physical normals and harmonic back-propagation.
y,r,c=S.symbols('y r c',positive=True)
def jet(x):
    v=S.expand(x)
    return sum(v.coeff(y,k)*y**k for k in range(3))
def trunc(x):
    return x.applyfunc(jet)
a=S.sqrt(3)
n1=S.Matrix([1,a])/2
n2=S.Matrix([1,-a])/2
Q=S.Matrix([0,y]) # displacement from the vertex
P=S.Matrix([-r+y*y/(2*r),0])
def impact(Q,P,n):
    u=jet(n.dot(Q))
    p=jet(n.dot(P))
    p0=p.subs(y,0)
    # Solve contact equation for the small time by coefficient matching.
    t1=-u.coeff(y,1)*y/p0
    t=jet(t1-(u+p*t1-c*t1**2/2)/p0)
    assert S.simplify(jet((c+u)*(1-t*t/2)+p*t-c))==0
    w=jet(p*(1-t*t/2)-(c+u)*t)
    return trunc(Q+2*n*jet(t*w)),trunc(P-2*n*jet((1-t*t/2)*w))
for normal in [n1,n2]*3:
    Q,P=impact(Q,P,normal)
assert Q==S.Matrix([0,y])
assert S.simplify(P[0]+r-y*y/(2*r))==0
assert S.simplify(P[1]+18*a*c*c*y*y/r**3)==0
print("Through degree two, Q-vertex =",list(Q))
print("P =",list(P))

# Direct physical flights at c=1, r=2, starting before the corner.
mp.dps=60
n=[mp.matrix([mp.mpf(1)/2,s*mp.sqrt(3)/2]) for s in (1,-1)]
def dot(x,y):return mp.fdot(x,y)
def flow(q,p,t):
    C,S=mp.cos(t),mp.sin(t)
    return q*C+p*S,p*C-q*S
def branch(y):
    q=mp.matrix([2,y])
    p=mp.matrix([-mp.sqrt(4-y*y),0])
    q,p=flow(q,p,-mp.mpf('.01'))
    origin=-mp.mpf('.01')
    word=''
    for j in range(3):
        roots=[]
        for i,u in enumerate(n):
            t=mp.findroot(lambda t:dot(u,flow(q,p,t)[0])-1,0)
            if t>mp.mpf('1e-45'):roots.append((t,i))
        t,i=min(roots)
        origin+=t
        q,p=flow(q,p,t)
        assert dot(n[i],p)<0 and dot(n[1-i],q)>1
        p-=2*dot(n[i],p)*n[i]
        word+=str(i+1)
    assert all(dot(u,p)>0 for u in n)
    q,p=flow(q,p,mp.mpf('.01')-origin)
    assert all(dot(u,q)>1 for u in n)
    return word
for sign in (-1,1):
    w=branch(sign*mp.mpf('1e-6'))
    assert w==('121' if sign<0 else '212')
    print('offset sign',sign,'physical word',w)
print("All checks passed.")
