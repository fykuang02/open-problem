"""Outward bounds for the variance and 12-term phase inequalities.
Only the Python standard library is used. Integers represent multiples of 1/D.
"""
from math import factorial,isqrt
from fractions import Fraction as Fr
D=10**22
def up(x,y):return -(-x//y)
def mul(x,y):return up(x*y,D)
def lo(x,y):return x*y//D
def power(x,n,fn):
    y=D
    while n:
        if n&1:y=fn(y,x)
        x=fn(x,x)
        n//=2
    return y
def expminus(x,upper):
    # Input is an exact scaled integer. 1-t <= exp(-t) <= 1-t+t^2/2.
    assert 0<=x<=100*D
    z=1<<28
    if upper:
        y=D-x//z+up(x*x,2*z*z*D)
        return power(y,z,mul)
    return power(D-up(x,z),z,lo)
# pi via Machin, and a rational check on the entropy root and thermal constants
def atan(s,n):
    return sum(Fr((-1)**i,(2*i+1)*s**(2*i+1)) for i in range(n))
pil=16*atan(5,20)-4*atan(239,21)
pih=16*atan(5,21)-4*atan(239,20)
assert Fr(31415926535897,10**13)<pil<pih<Fr(31415926535898,10**13)
phl=(D+isqrt(5*D**2))//2
phh=phl+1
def entropy_data(beta):
    x0=expminus(beta,False);x1=expminus(beta,True)
    y0=expminus(mul(beta,phh),False);y1=expminus(lo(beta,phl),True)
    z0=D+x0+y0;z1=D+x1+y1
    el=(x0+lo(phl,y0))*D//z1
    eh=up((x1+mul(phh,y1))*D,z0)
    # entropy greater than log 2 exactly if Z > 2 exp(-beta e)
    return z0-2*expminus(lo(beta,el),True),z1-2*expminus(mul(beta,eh),False)
bb0=1491546*D//10**6;bb1=1491548*D//10**6
assert entropy_data(bb0)[0]>0 and entropy_data(bb1)[1]<0
x0=Fr(expminus(bb1,False),D);x1=Fr(expminus(bb0,True),D)
y0=Fr(expminus(mul(bb1,phh),False),D);y1=Fr(expminus(lo(bb0,phl),True),D)
# tau=xy/((1+x+y)*(x+phi^2 y+(phi-1)^2 xy))
def denominator(x,y,p):
    return (1+x+y)*(x+p*p*y+(p-1)**2*x*y)
kl=2*pil**2*x0*y0/denominator(x1,y1,Fr(phh,D))
kh=2*pih**2*x1*y1/denominator(x0,y0,Fr(phl,D))
assert Fr(64757,100000)<kl<kh<Fr(64759,100000)
assert Fr(75562,10**6)<Fr(bb0,D)/(2*pih*pih)
assert Fr(bb1,D)/(2*pil*pil)<Fr(75563,10**6)
print('thermal parameter bounds passed')

def phase_grid():
    N=256
    qs=[(1,0),(0,1)]
    for _ in range(5):
        qs.insert(0,tuple(x-y for x,y in zip(qs[1],qs[0])))
        qs.append(tuple(x+y for x,y in zip(qs[-1],qs[-2])))
    assert sum((abs(i)+abs(j))**2 for i,j in qs)==544
    c=[]
    for j in range(N):
        x=2*min(j,N-j)*pil/N
        # degree 22, with uniform remainder and pi allowance
        v=sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(12))
        v-=pih**24/factorial(24)+pih-pil
        c.append(v.numerator*D//v.denominator)
    bot=min(sum(c[(i*x+j*y)%N] for i,j in qs) for x in range(N) for y in range(N))
    lower=Fr(bot,D)-Fr(5*544,N*N)
    assert lower>=-12*Fr(39,100)
    print('12-term phase average lower, rounded down in millionths',lower*10**6//12)

# A=a+phi b, U=a-b/phi. Keep 0<A<N and |U|<4.
N=1000
step=16
terms=18
def modes():
    # |b|=|A-U|/sqrt5. |a|<=4+|b|/phi.
    for b in range(-3,N//2+4):
        for a in range(b*618//1000-7,b*618//1000+8):
            Al=a*D+min(phl*b,phh*b);Ah=a*D+max(phl*b,phh*b)
            Ul=(a+b)*D-max(phl*b,phh*b);Uh=(a+b)*D-min(phl*b,phh*b)
            if Ah<=0 or Al>=N*D or Ul>=4*D or Uh<=-4*D:continue
            assert 0<Al<=Ah<N*D and -4*D<Ul<=Uh<4*D
            ul=min(abs(Ul),abs(Uh)) if Ul*Uh>0 else 0
            uh=max(abs(Ul),abs(Uh))
            xl=64757*ul**2//(100000*5*D*step)
            xh=up(64759*uh**2,100000*5*D*step)
            # Normalizations at lambda=1/step, before the exponential
            cl=75562*D**3//(10**6*step*Ah**2)
            ch=up(75563*D**3,10**6*step*Al**2)
            yield cl,ch,xl,xh
def compute():
    ix0,ix1=9*step,24*step
    # store coordinates of the cosh factorization, scaled by 1/j!
    results=[[0]*(4+terms) for _ in range(ix1-ix0)]
    count=0
    for cl,ch,xl,xh in modes():
        count+=1
        # Positive sums for a whole slab [i/step,(i+1)/step]
        wh=expminus(xl,True);wl=expminus(xh,False)
        wf=expminus(xl//2,True)
        ha=power(wh,ix0,mul);la=power(wl,ix0+1,lo);fa=power(wf,ix0,mul)
        for i,R in enumerate(results,ix0):
            c=mul((i+1)*ch,ha)
            R[0]+=mul(c,c)                    # twice S
            R[1]+=lo(lo(cl*i,la),la)           # lower eta
            R[2]+=mul((i+1)*ch,fa)             # half exponent sum
            R[3]+=c
            # exp(-2x) (2x)^j / j!, lower x in exp, upper x in powers
            u=mul(c,ha)
            v=2*xh*i
            for j in range(terms):
                R[4+j]+=u
                u=up(u*v,D*(j+1))
            ha=mul(ha,wh);la=lo(la,wl);fa=mul(fa,wf)
    print('retained modes',count,'lambda intervals',len(results))
    # Missing coefficient mass < 0.0044, by the elementary tail in the note.
    tail=44*D//10000
    worst=0
    for i,R in enumerate(results,ix0):
        S=up(R[0]+mul(tail,tail),2)
        eta=R[1]
        T=sum(up(mul(z,z)*factorial(j)**2,factorial(2*j)) for j,z in enumerate(R[4:]))
        T+=up(2**(2*terms)*mul(R[2],R[2]),3**(2*terms))
        assert T<=D//4
        # Positive semidefinite quadratic form, omitted part at most tail^2.
        T+=tail+mul(tail,tail)
        V=S+up(T,3)-(7*eta)//30+up(49*D,1200)
        if V>worst:worst,idx=V,i
    print('variance upper in billionths, rounded up',up(worst*10**9,D),'at interval',idx,'/',step)
    assert worst<8*D//100
    assert Fr(139,100)*Fr(8,100)*4*Fr(1492,1000)**2<1
    print('upper fraction strictly below one quarter')
if __name__=='__main__':
    phase_grid()
    compute()
