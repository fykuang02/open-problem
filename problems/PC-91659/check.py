"""Finite checks on the excursion identities and the pair comparison."""
from fractions import Fraction as F
from itertools import product

# Killed walk on a 3 x 3 x 3 box, conditioned on exit through one fixed edge.
box=list(product(range(3),repeat=3))
n=len(box)
def green(V=None):
    if V is None: V=[F(0)]*n
    a=[[F(i==j)*(1-V[i])-F(sum(abs(u-v) for u,v in zip(x,y))==1,6)
        for j,y in enumerate(box)]+[F(i==j) for j in range(n)] for i,x in enumerate(box)]
    for j in range(n):
        d=a[j][j]
        a[j]=[v/d for v in a[j]]
        for i in range(n):
            if i!=j:
                w=a[i][j]
                a[i]=[x-w*y for x,y in zip(a[i],a[j])]
    return [row[n:] for row in a]
G=green()
h=[row[box.index((2,1,1))]/6 for row in G]
hit=lambda a,x:G[a][x]*h[x]/(G[x][x]*h[a])
k=0
for a,x,y in product(range(n),repeat=3):
    if x>=y or max(hit(x,y),hit(y,x))>F(1,4):continue
    A,B,c,d=hit(a,x),hit(a,y),hit(x,y),hit(y,x)
    firstX,firstY=(A-d*B)/(1-c*d),(B-c*A)/(1-c*d)
    assert 0<=min(firstX,firstY) and firstX+firstY<=1
    assert firstX+firstY>=F(4,5)*(A+B)
    assert A*G[x][x]==G[a][x]*h[x]/h[a]
    k+=1
assert k>0
print("Exact excursion comparisons:",k)
for d in range(3,21):
    g,m,E=F(3,2),F(13,7),F(19,4)
    c=m/(4*d*E)
    assert c*g*m-2*g*c*c*d*E==g*m*m/(8*d*E)
print("Optimized coefficient verified for d = 3,...,20")

# On this finite box tilt the paths before killing, changing f only
# at the center. Test G_V e = f, weighted mean occupation and diagonal.
center=box.index((1,1,1))
f=[1+F(i==center,20) for i in range(n)]
def step(g):
    return [sum(g[j] for j,y in enumerate(box) if sum(abs(u-v) for u,v in zip(x,y))==1)/F(6) for x in box]
e=[1-v for v in step([1]*n)]
V=[(v-p-e[i])/v for i,(v,p) in enumerate(zip(f,step(f)))]
T=green(V)
assert max(sum(G[i][j]*abs(V[j]) for j in range(n)) for i in range(n))<1
for i in range(n):
    assert sum(T[i][j]*e[j] for j in range(n))==f[i]
    assert sum(e[j]*T[j][i]*f[i] for j in range(n))==f[i]**2
    assert T[i][i]==G[i][i]+sum(G[i][j]*V[j]*T[j][i] for j in range(n))
print('Tilted first moments and Green resolvent verified at all 27 sites')
