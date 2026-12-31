from itertools import permutations
from fractions import Fraction as Q
def f(x,d):
    return x*(1+(d-x)**2)-Q(25,4)
for x in range(9):
    assert f(x,Q(13,4))==(x-Q(5,4))**2*(x-4)
assert [f(x,4)>0 for x in (0,1,2,4,5)]==[False,True,True,False,True]
for u in range(-6,7):
    for v in range(-6,7):
        x,y=Q(u,9),Q(v,9)
        a,b=Q(1,2)+x,-1+y
        assert -a+(Q(13,4)-a*a-b*b)*b+Q(5,2)==x*x-x*y+3*y*y-(x*x+y*y)*y
print('fold and escape polynomial checks passed')
for q in range(3,8):
    count=0
    for seq in permutations(range(q)):
        ranks=[seq.index(i) for i in range(q)]
        m=sum(ranks[(i+1)%q]<ranks[i] for i in range(q))
        for k in range(q):
            def pulse(w):
                for i in seq:
                    if (w+1)%q==i:w+=1
                return w
            v=pulse(k)
            w=v
            for _ in range(m):w=pulse(w)
            assert w==v+q
            count+=1
    print(q,'sites, cases checked', count)
