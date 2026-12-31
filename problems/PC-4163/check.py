from fractions import Fraction as F

# Exact rational rotation approximants. Only the symbolic code is tested.
for n,a in [(10,3),(38,11),(106,31)]:
    s = [int(2*((a*k)%n)<n) for k in range(n)]
    assert sum(s)==n//2
    assert len({(a*k)%n for k in range(n)})==n
    for d in range(n):
        mismatches = sum(s[k]!=s[(k+d)%n] for k in range(n))
        delta = F(min(a*d%n,(-a*d)%n),n)
        assert F(mismatches,n)==2*delta
        two = sum((s[k],s[(k+1)%n]) !=
                  (s[(k+d)%n],s[(k+d+1)%n]) for k in range(n))
        assert F(two,n)<=min(1,4*delta)
    print('period',n,'all shifts satisfy singleton identity and two-layer bound')
