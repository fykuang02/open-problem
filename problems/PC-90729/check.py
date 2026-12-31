from fractions import Fraction
assert 4*Fraction(1,10**7)<Fraction(1,10**6)
count=0
for L in [64,94,128,1024]:
    for R in [1,2,3,6]:
        for n in range(1,L//7+1):
            mid=n-1
            d=[min(abs(2*x-mid),2*L-abs(2*x-mid)) for x in range(L)]
            assert [x for x in range(L) if d[x]<=n-1]==list(range(n))
            bins=[v//(4*R+2) for v in d]
            assert max(bins.count(j) for j in set(bins))<=2*(2*R+1)
            assert len(set(bins[:n])&set(bins[n:]))<=1
            for x in range(L):
                touched=[bins[(x+i)%L] for i in range(-R,R+1)]
                assert max(touched)-min(touched)<=1
            count+=1
print("Folded geometries verified",count)
