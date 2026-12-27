"""PC-7212 cascaded-chain algebra, Python 3 standard library."""
from math import sqrt, comb
from itertools import permutations


def dimers(M,p,phase=1.):
    u=sqrt(1-p)
    v=sqrt(p/2)*phase
    state=[1.+0j]
    for _ in range(M):
        state=[a*b for a in state for b in (u,v,-v,0.)]
    return state


def exchange(n,psi,j):
    # Zero-based adjacent sites j and j+1. U=(I+iP)/sqrt(2).
    mask=3<<(n-j-2)
    def other(i):
        return i^mask if (i&mask) not in (0,mask) else i
    return [(a+1j*psi[other(i)])/sqrt(2) for i,a in enumerate(psi)]


def state(M,p,phase=1.):
    z=dimers(M,p,phase)
    for j in range(1,2*M-1,2):
        z=exchange(2*M,z,j)
    return z


def avg(psi,ops):
    n=len(psi).bit_length()-1
    out=0j
    for i,x in enumerate(psi):
        k=i
        for j,s in ops:
            b=1<<(n-1-j)
            z=-1 if i&b else 1
            if s in 'XY':
                k^=b
            if s=='Y':
                x*=1j*z
            elif s=='Z':
                x*=z
        out+=psi[k].conjugate()*x
    assert abs(out.imag)<1e-11
    return out.real


def chirality(psi,j):
    raw=con=0.
    for a in permutations('XYZ'):
        s=1 if ''.join(a) in ('XYZ','YZX','ZXY') else -1
        ops=list(zip(range(j,j+3),a))
        t=avg(psi,ops)
        raw+=s*t
        ms=[avg(psi,[o]) for o in ops]
        disc=sum(ms[k]*avg(psi,ops[:k]+ops[k+1:]) for k in range(3))
        con+=s*(t-disc+2*ms[0]*ms[1]*ms[2])
    return raw,con


def dark_check(M,p):
    # Rate Gamma=1. Real positive drive. Delta=(-.5,+.5) before the exchanges.
    n=2*M
    omega=sqrt(p/(1-p))/2
    psi=state(M,p,(1+1j)/sqrt(2))
    delta=[-.5,.5]*M
    for j in range(1,n-1,2):
        delta[j],delta[j+1]=delta[j+1],delta[j]
    h=[0j]*len(psi)
    jump=h.copy()
    bits=[1<<(n-1-j) for j in range(n)]
    for i,w in enumerate(psi):
        for j,b in enumerate(bits):
            h[i^b]+=omega*w
            if i&b:
                jump[i^b]+=w
                h[i]-=delta[j]*w
                for k,c in enumerate(bits):
                    if not i&c:
                        h[i^b^c]+=(-.5j if j<k else .5j)*w
    for v in (jump,h):
        assert sum(abs(x)**2 for x in v)<1e-23
    masses=[sum(abs(w)**2 for i,w in enumerate(psi) if i.bit_count()==j)
            for j in range(n+1)]
    for j in range(M+1):
        assert abs(masses[j]-comb(M,j)*p**j*(1-p)**(M-j))<2e-13
    assert sum(masses[M+1:])<1e-25


def long_check(M,p):
    from functools import lru_cache
    from itertools import product
    psi=state(M,p)
    # Each selected block is a separate classical random variable.
    cells=[[(0,'Y',1)]]
    cells.extend([[(2*j-1,'X',1),(2*j,'X',-1)] for j in range(1,M)])
    cells.append([(2*M-1,'Y' if M%2 else 'Z',1)])

    @lru_cache(None)
    def moment(mask):
        factors=[row for i,row in enumerate(cells) if mask>>i&1]
        ans=0.
        for term in product(*factors):
            sign=1
            for _,_,s in term:
                sign*=s
            ans+=sign*avg(psi,[(j,a) for j,a,_ in term])
        return ans

    @lru_cache(None)
    def cumulant(mask):
        # Partition by the block containing the lowest occupied bit.
        ans=moment(mask)
        sub=(mask-1)&mask
        while sub:
            if sub&(mask&-mask):
                ans-=cumulant(sub)*moment(mask^sub)
            sub=(sub-1)&mask
        return ans
    got=cumulant((1<<(M+1))-1)
    k=M//2
    predicted=(-1)**(k+1)*p**(3*k+(M%2))
    assert abs(got-predicted)<1e-12, (M,got,predicted)
    return got


def three_check(p):
    z=state(3,p)
    for axis in "XY":
        assert abs(avg(z,[(i,axis) for i in range(6)])-(-p)**3)<1e-12
    for j,w in [(0,1.),(2,.5)]:
        raw,con=chirality(z,j)
        assert abs(raw-(4*p-p*p if j==0 else 1.5*p*p))<1e-12
        assert abs(con-w*p*p*(3-8*(1-p)**2))<1e-12
        ops=list(zip(range(j,j+3),'XXX'))
        got=avg(z,ops)-avg(z,ops[:1])*avg(z,ops[1:])
        assert abs(avg(z,ops[1:2]))+abs(avg(z,ops[2:]))<1e-12
        assert abs(got-w*sqrt(2*p*(1-p))*p*(2*p-1))<1e-12
    # Undo the previous exchange and check both product-cut tests.
    z=state(3,p)
    z=[a.conjugate() for a in exchange(6,[b.conjugate() for b in z],1)]
    assert abs(avg(z,[(2,'Y')]))<1e-13
    for j in (3,4):
        assert abs(avg(z,[(2,'Y'),(j,'Y')])+p/2)<1e-13


if __name__=='__main__':
    for p in (.07,.35,.5,.71,.9,.98):
        for M in range(1,6):
            dark_check(M,p)
        three_check(p)
    print("30 dark vectors passed. 6 chirality, connected X and decoded Y tests passed.")
    for M in range(1,6):
        long_check(M,.4)
        print("M, p=.9 cumulant",M,round(long_check(M,.9),9))
    p=.9
    print("p=.9, bulk raw chi, connected chi, connected X")
    print(1.5*p*p,.5*p*p*(3-8*(1-p)**2),.5*sqrt(2*p*(1-p))*p*(2*p-1))
    print("N=42, p=.9, long cumulant, biseparable defect threshold")
    print(-p**31,(1-sqrt(1-p*p/4))/2)
    print("N=42, p=.99, Bell expression",2*sqrt(2)*.99**21)
    print("p=.9, bulk visibility threshold",(2/(3*p*p))**(1/3))
