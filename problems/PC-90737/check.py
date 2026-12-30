"""Upper certificates for the two limiting losses, with rational intervals."""
from fractions import Fraction as Q
from math import isqrt


def sqrt_lo(x):
    m=10**12
    return Q(isqrt((m*m*x.numerator)//x.denominator),m)


def sqrt_hi(x):
    return sqrt_lo(x)+Q(1,10**12)


def zeta_hi(N=100):
    return sum(1/(k*k*sqrt_lo(Q(k))) for k in range(1,N+1))+Q(2,3)/N/sqrt_lo(Q(N))


def bound(a,c):
    pi_lo=Q(314159,100000)
    z=zeta_hi()
    high=48*z*c*c*sqrt_hi(c)/(2*pi_lo*sqrt_lo(2*pi_lo)*a*a)
    # Weight at r^2 is (1-r^2/a^2)^2, r <= a.
    def integral(r,j):
        return r**(j+1)/(j+1)-2*r**(j+3)/((j+3)*a*a)+r**(j+5)/((j+5)*a**4)
    u=min(sqrt_hi(2*c),a)
    v=min(sqrt_lo(2*c),a)
    radial=2*c*integral(u,0)+integral(a,2)-integral(v,2)
    low=sqrt_hi(9*radial/pi_lo**2)
    return low,high


def density_bound(a,c):
    # The free entropy term evaluated with energy share 3/5.
    assert 0 < a <= 4
    pi_lo=Q(314159,100000)
    scale=Q(12,5)*pi_lo
    high=Q(5,2)*zeta_hi()*c*c*sqrt_hi(c)/(scale*sqrt_lo(scale)*a*a)
    def integral(r,j):
        return r**(j+1)/(j+1)-2*r**(j+3)/((j+3)*a*a)+r**(j+5)/((j+5)*a**4)
    u=min(sqrt_hi(2*c),a)
    v=min(sqrt_lo(2*c),a)
    radial=2*c*integral(u,0)+integral(a,2)-integral(v,2)
    low=sqrt_hi(Q(3,8)*radial/(pi_lo*pi_lo))
    assert 35*a**3 < 625*pi_lo*pi_lo  # cost of positive excess field
    return low,high


if __name__=="__main__":
    assert zeta_hi()<Q(1342,1000)
    for a,c in [(Q(7,5),Q(2,5)),(Q(1),Q(1,4)),(Q(1,2),Q(1,10))]:
        low,high=bound(a,c)
        print("a,c =",a,c,"upper losses and certified remainder (rounded):",
              *[f"{float(x):.8f}" for x in (low,high,1-low-high)])
        assert 1-low-high>Q(3,100)
    # Check the joint-limit lower bounds for the minority filling form.
    for a,c,claim in [(Q(8,5),Q(1),Q(68,100)),(Q(39,10),Q(10,3),Q(5,100)),
                      (Q(4),Q(7,2),Q(6,1000))]:
        low,high=density_bound(a,c)
        assert 1-low-high>claim
        print("density a,c =",a,c,"upper losses and certified remainder (rounded):",
              *[f"{float(x):.8f}" for x in (low,high,1-low-high)])
    for field,density in [(Q(2,5),Q(10,3)),(Q(21,50),Q(7,2))]:
        assert field**3*24**2 < density**3
    print("two strict field-to-density comparisons verified")
    # Bond form h = n1+n2-hop: kernel is span of vacuum and symmetric singleton.
    # On 3 sites, estimate local ranks directly by exact elimination.
    for n in range(4):
        states=[x for x in range(8) if x.bit_count()==n]
        rows=[]
        for x in states:
            row=[Q(0)]*len(states)
            for i in range(2):
                mask=3<<i
                k=(x&mask).bit_count()
                row[states.index(x)]+=k
                if k==1:
                    row[states.index(x^mask)]-=1
            rows.append(row)
        rank=0
        for col in range(len(states)):
            j=next((k for k in range(rank,len(rows)) if rows[k][col]),None)
            if j is None:
                continue
            rows[rank],rows[j]=rows[j],rows[rank]
            for k in range(rank+1,len(rows)):
                q=rows[k][col]/rows[rank][col]
                rows[k]=[u-q*v for u,v in zip(rows[k],rows[rank])]
            rank+=1
        assert len(states)-rank==int(n<2)
    print("three-site sectors verified")
