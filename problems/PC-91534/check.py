from itertools import product, groupby
from fractions import Fraction as F
count=0
for L in range(2,13):
    for bits in product((0,1),repeat=L):
        if not 0<2*sum(bits)<=L:
            continue
        a=list(range(L))
        paired=[]
        while any(bits[i] for i in a):
            j=next(j for j in range(len(a)-1) if bits[a[j]]!=bits[a[j+1]])
            paired.append(a[j:j+2])
            del a[j:j+2]
        slots=sorted(i for pair in paired for i in pair)
        assert all(not any(x<i<y for i in a) for x,y in paired)
        for _,group in groupby(enumerate(slots),lambda t:t[1]-t[0]):
            run=[x for i,x in group]
            assert 2*sum(bits[x] for x in run)==len(run)
            dest=[x for pair in paired if pair[0] in run for x in pair]
            for z in range(2*len(run)):
                for i in range(z%2,len(run)-1,2):
                    dest[i:i+2]=sorted(dest[i:i+2])
            assert dest==run
        count+=1
print("matched and routed supports",count)
for K in range(2,8):
    eig=[F(2*j,K*(K+1)) for j in range(1,K+1)]
    det=F(1)
    for x in eig:
        det*=x
    assert det<=min(eig)
print("determinant floor checked on rational spectra")
