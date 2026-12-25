"""Finite part of the degree-two PPW sum estimate. Exact integer arithmetic."""
Q=1<<50
S=1<<600
def ceildiv(x,y):
    assert y>0
    return -(-x//y)

def sign(n,z):
    # Sign of normalized J_(n/2-1)(sqrt(z/Q)).
    # The j=0 term equals 1, and every term is in units of 1/S.
    lower=upper=lo=hi=S
    for j in range(1,2000):
        den=Q*2*j*(n+2*j-2)
        lo=lo*z//den
        hi=ceildiv(hi*z,den)
        # The sum to j-1 has an alternating tail bounded by term j.
        if z<den:
            if lower>hi:return 1
            if upper<-hi:return -1
        if j%2:lower-=hi;upper-=lo
        else:lower+=lo;upper+=hi
    raise ArithmeticError((n,z))

def first(n):
    x=1
    while sign(n,Q*x*x)>0:x+=1
    l=Q*(x-1)**2;h=Q*x*x
    while h-l>1:
        m=(h+l)//2
        if sign(n,m)>0:l=m
        else:h=m
    return l,h

def main():
    A={n:first(n)[0] for n in range(3,258)}
    gap={}
    for n in range(3,256):
        gap[n]=A[n]//n-ceildiv(4*Q,n+2)-ceildiv(n*(A[n+2]+1),(n+2)**2)
        assert gap[n]*100>Q
        if n in (3,4,5,8,16,32,64,128,255):
            print('n',n,'lower numerators for a,b',A[n],A[n+2])
    print('dimension range 3..255, denominator',Q)
    print('minimum certified numerator',min(gap.values()))
    print('all degree-two gaps exceed 1/100')
if __name__=='__main__': main()
