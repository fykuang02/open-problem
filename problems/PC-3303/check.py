"""Check GHNS exponents exactly, and simulate the hard support identity on two sites."""
from fractions import Fraction as Q
from itertools import product
g,a,b,k = Q(1,10),Q(7,40),Q(1,20),Q(1,10000)
n,nb,t,q = Q(4,3),(5-b)/3,Q(2),Q(2)
x = [Q(1,6)+a+(q+t)/2,1-3*g/2+(n+nb)/2]
x += [n+y for y in [1+b/6,Q(7,6)+g/2-a,Q(4,3)-2*g-k,Q(4,3)+2*g-3*a,
                    Q(4,3)+3*g/4-3*a/2-k,Q(4,3)-a-k,1+4*g/5-3*a/10]]
x += [t+y for y in [Q(1,3)+4*g/5-3*a/10,Q(2,3)+6*g-5*a,
                    Q(2,3)+11*g/2-7*a/2,Q(5,6)+13*g/2-6*a]]
x += [z+y for z in [t/2,Q(1,3)+n/2] for y in [Q(3,2)-g-k,Q(3,2)+21*(g-a)/10-k]]
x += [(t+n)/2+y for y in [1+g/2-k,1+7*g/4-3*a/2-k,1+9*g/2-7*a/2-k,1-a-k]]
assert min(x)-Q(7,3)==Q(1,120)
print(len(x),"kinetic error powers, minimum excess",min(x)-Q(7,3))

# Two sites, one particle per spin, coefficient matrix C with forbidden diagonal.
# Low and high projections in real space suffice to test (1) before normal ordering.
P=[[Q(1,2)]*2 for _ in range(2)]
U=[[int(i==j)-P[i][j] for j in range(2)] for i in range(2)]
def diag_value(L,C,R,i):
    return sum(L[i][j]*C[j][h]*R[h][i] for j,h in product(range(2),repeat=2))
cases=0
for u,v in product(range(-8,9),repeat=2):
    C=[[0,u],[v,0]]
    for i in range(2):
        A,B,F,G=[diag_value(L,C,R,i) for L,R in [(U,U),(P,P),(U,P),(P,U)]]
        D=F+G
        assert A+B+D==0
        assert 2*A*B+2*A*D==-2*A*A
        assert A*A==(B+D)**2
        cases+=1
print(cases,"two-site support tests passed")
# Unit hard distance. Approximate radial sources by finite mixtures of shells.
for j in (4,16,64,256):
    h=Q(1,j)
    r=[1-h+c*h/10 for c in (1,2,3,4)]
    mass=1-2*h  # divided by 8 pi
    J=sum(mass**2/max(i,j) for i,j in product(r,repeat=2))/len(r)**2
    assert mass**2<=J<=mass
    assert 1-2*h<=2*mass-J<=1
    print("shell thickness",float(h),"normalized 2g-J",round(float(2*mass-J),7))
