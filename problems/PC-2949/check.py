from math import factorial
from fractions import Fraction as Q
def ex(a):
    x=Q(a)
    low=sum(x**k/factorial(k) for k in range(13))
    return low,low+2*x**13/factorial(13)
# log(4)<1.4, log(41)<3.8, log(pi/2)>.44
assert ex('1.4')[0]>4
assert ex('1.9')[0]**2>41
assert ex('.44')[1]<Q(314,200)
assert (Q('1.4')+2*(1+Q('3.8')))/40<Q('.28')
assert Q(39,40)*Q('.44')>Q('.42')
# Verify all paths on the d=2 shell between sup radii 2 and 4 up to length 4.
# Permit a larger degree budget than in the theorem to test exception bookkeeping.
from itertools import product
r=lambda p:max(map(abs,p))
B=2
count=0
for x in product(range(-2,3),repeat=2):
    if r(x)!=B:continue
    for m in range(2,5):
        for y in product([(1,0),(-1,0),(0,1),(0,-1)],repeat=m):
            q=x;path=[q]
            for t in y:
                q=tuple(i+j for i,j in zip(q,t));path.append(q)
            if r(q)!=4 or len(set(path))!=len(path) or any(r(t)<2 or r(t)>4 for t in path):continue
            k=next(i for i in range(2) if abs(q[i])==4)
            assert sum(t[k]*q[k]!=4 for t in y)<=m-B
            for inds in product((1,3),repeat=m):
                assert inds.count(1)>=m-(sum(inds)-B)//2
                count+=1
print("exponential margins and",count,"path and index tests passed")
