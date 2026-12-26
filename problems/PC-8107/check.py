"""Integer tests of the charged oscillator bound and sensitivity to missing strip levels."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations

# All states in the rank-two Heisenberg vacuum module, by dual-Z3 charge.
M=12
p=Counter({(0,0):1})
for n in range(1,M+1):
    for q in (1,2):
        for h in range(n,M+1):
            for j in range(3):
                p[h,j]+=p[h-n,(j-q)%3]
# Independent root-of-unity trace. Each oscillator pair contributes
# 1/(1+z^n+z^(2n))=(1-z^n)/(1-z^(3n)).
def euler(coeff,n,m):
    return [sum(a*coeff[i-k*n] for k,a in enumerate(m) if k*n<=i)
            for i in range(M+1)]
total=[1]+[0]*M
trace=total.copy()
for n in range(1,M+1):
    total=euler(total,n,range(1,M+2))
    trace=euler(trace,n,[1,-1])
    trace=euler(trace,3*n,[1]*(M+1))
for h in range(M+1):
    assert 3*p[h,0]==total[h]+2*trace[h]
    assert 3*p[h,1]==3*p[h,2]==total[h]-trace[h]
print('h 0 through 12')
for q in (0,1,2):
    print('dual charge',q,'multiplicities',*(p[h,q] for h in range(M+1)))

# Check neutral fusion eigenvalues and line conjugation in the pi_1 test.
for s in (-1,1):
    a,b=F(3,2),F(s,2)
    assert (a*a+13*b*b,2*a*b)==(1+3*a,3*b)
for k in range(3):
    assert {(k+2*j)%3 for j in range(3)}=={0,1,2}
print('neutral eigenvalues and orbit of noninvertible lines verified')

# Check nondegeneracy at grades 2 and 3 by an explicit annihilation test.
# The dual monomial reverses charge and pairs only with its own occupation vector.
def gram(words):
    from math import factorial
    def pair(x,y):
        if Counter(x)!=Counter(y):return 0
        a=1
        for (m,q),n in Counter(x).items():a*=m**n*factorial(n)
        return a
    return [[pair(x,y) for y in words] for x in words]
g2=gram([[(2,1)],[(1,2),(1,2)]])
g3=gram([[(1,1)]*3,[(1,2)]*3,[(2,1),(1,2)],[(2,2),(1,1)]])
for g in [g2,g3]:
    assert all((g[i][j]>0)==(i==j) for i in range(len(g)) for j in range(len(g)))
    print('oscillator squared norms',*(g[i][i] for i in range(len(g))))

# Rounded low ranks of Tables I and II of arXiv:2611.26257.
# A monotone injection of predicted levels into a measured list
# allows extra levels. Test every small sublist.
def threshold(pred,obs):
    # bottleneck matching of a sorted sublist, milli-units
    cost=min(max(abs(w-1000*k) for k,w in zip(pred,test))
             for test in combinations(obs,len(pred)))
    assert obs[-1]-1000*pred[-1]>=cost
    return cost
aa=[0,2000,2724,3010,3154,3751,3828,4030,4080,4206,4218,4756]
at=[912,1915,2921,2933]
for q,r,values in [(0,3,aa),(0,4,aa),(1,2,at)]:
    u=[k for k in range(r+1) for _ in range(p[k,q])]
    val=threshold(u,values)
    print('charge',q,'through',r,'min maximum discrepancy / 1000',val)
    assert val=={(0,3):751,(0,4):756,(1,2):921}[q,r]

# Virasoro vacuum Gram matrix for the commutant at grade six.
from functools import lru_cache
import sympy as sp
z=sp.symbols('z')
@lru_cache(None)
def vacuum(word):
    if sum(word):return 0
    if not word:return 1
    if word[0]<2 or word[-1]>-2:return 0
    i=next(i for i in range(len(word)-1) if word[i]>=0 and word[i+1]<0)
    a,b=word[i:i+2]
    L,R=word[:i],word[i+2:]
    return (vacuum(L+(b,a)+R)+(a-b)*vacuum(L+(a+b,)+R)
            +(z*(a**3-a)*vacuum(L+R)/12 if a==-b else 0))
basis=[(6,),(4,2),(3,3),(2,2,2)]
K=sp.Matrix([[vacuum(u[::-1]+tuple(-i for i in v)) for u in basis] for v in basis])
expected=3*z**4*(2*z-1)*(5*z+22)**2*(7*z+68)/4
assert sp.simplify(K.det()-expected)==0
print('coset grade-six determinant',sp.factor(K.det()))

# Fractional point splitting and the multiplicities of original charged states.
x=sp.Symbol('x',positive=True)
for a in (sp.Rational(1,3),sp.Rational(2,3)):
    regular=(x**a*(a/(1-x)+x/(1-x)**2)-x/(1-x)**2)/x
    assert sp.limit(regular,x,1)==sp.Rational(1,9)
from math import prod,exp,pi
def eta(y):
    return exp(-pi*y/12)*prod(1-exp(-2*pi*n*y) for n in range(1,150))
for y in (.52,1.,1.89,3.):
    # Twining as a two-oscillator trace on the S transformed torus.
    q=exp(-2*pi/y)
    trace_s=q**(-1/6)*prod((1+q**n+q**(2*n))**-2 for n in range(1,150))
    ratio=trace_s/(eta(y)/eta(y/3))**2
    assert abs(ratio-3)<2.e-12
print('both fractional ground weights 1/9 and four S-transform checks passed')
# A_m counts partitions with no part divisible by three.
A=[1]+[0]*M
for n in range(1,M+1):
    if n%3:A=euler(A,n,[1]*(M+1))
# Independent product using the eta quotient in the variable q^(1/3).
B=[1]+[0]*M
for n in range(1,M+1):
    B=euler(euler(B,3*n,[1,-1]),n,[1]*(M+1))
assert A==B
local=Counter()
for r in range(M+1):
    for s in range(M-r+1):
        if (r-s)%3==0:local[r+s]+=3*A[r]*A[s]
print('periodic multiplicities per nonzero charge by 3*(Delta-2/9)',*(local[i] for i in range(7)))
assert local[0]==3 and local[1]==0 and local[2]==3 and local[3]==12
