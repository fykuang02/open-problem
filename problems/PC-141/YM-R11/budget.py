"""Rational checks for a total Peter-Weyl budget at b=10."""
from fractions import Fraction as F
from math import factorial, isqrt

if not __debug__:
    raise SystemExit("Assertions required")


def h(d):
    return isqrt(10000*(484+d*d))-2376


def exp_upper(x):
    # Sum exp(|x|/128) with a ratio bound on the omitted positive terms.
    y=abs(x)/128
    assert y<=1
    a=sum(y**j/factorial(j) for j in range(13))
    b=a+y**13/factorial(13)/(1-y/14)
    t=b if x>=0 else 1/a
    # Round the base upwards before powering.
    return F(1+(t*10**14)//1,10**14)**128


def sum_bound(a,k,cap):
    def term(d):
        return d**k*exp_upper(-a*h(d)/100)
    # For d>=80, h(d)>=100*d-2376. Consecutive upper
    # majorant terms have ratio at most (81/80)^k exp(-a).
    ratio=F(81,80)**k*exp_upper(-a)
    assert ratio<1
    tail=80**k*exp_upper(-a*(80-F(2376,100)))/(1-ratio)
    total=sum(term(d) for d in range(1,80))+tail
    assert total<cap
    print("power, floor(10^6 times upper sum), ceiling",k,int(total*10**6),cap)


def main():
    c=F(51,100)
    assert 4*(2*c-1)>c**4 and h(1)==-174
    assert 22+c+1+F(1,4)==F(2376,100)
    log_lower=sum(F((-1)**(i+1),i*10**i) for i in range(1,5))
    assert log_lower/4>F(1,42)
    assert sum(F(100**r,factorial(r)*factorial(r+1)) for r in range(24))>4000000
    assert F(900,400**2)<F(1,4)
    assert exp_upper(F(40))<2**65
    sum_bound(F(34,100),0,19)
    sum_bound(F(90,100),2,820)
    print("side, E, largest j with eta <= 2^(-j)")
    for L in (4,8,12,16,24):
        E=3*L**3
        a,b=11**E,10**E
        j=(a.bit_length()-b.bit_length())//4
        while (b<<(4*j))>a:
            j-=1
        assert (b<<(4*j))<=a<(b<<(4*j+4))
        print(L,E,j)


if __name__=="__main__":
    main()
