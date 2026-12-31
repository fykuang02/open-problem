from fractions import Fraction as F
from itertools import combinations,product
from math import factorial,prod,comb

def connected(k,p):
    h=[0,1]
    for n in range(2,k+1):
        h.append(1-sum(comb(n-1,j-1)*h[j]*(1-p)**(j*(n-j)) for j in range(1,n)))
    return h[k]

def trees(k,p):
    total=0
    for bars in combinations(range(2*k-2),k-1):
        a=(-1,)+bars+(2*k-2,)
        c=[v-u-1 for u,v in zip(a,a[1:])]
        q=1
        H=0
        for j in c:
            if q==0: break
            H+=q-1
            q+=j-1
        else:
            total+=factorial(k-1)//prod(factorial(j) for j in c)*p**(k-1)*(1-p)**(comb(k-1,2)-H)
    return total

for k,p in product(range(1,10),[F(1,7),F(2,5),F(3,4)]):
    assert trees(k,p)==connected(k,p)
print("BFS connectivity identity agrees with component recursion for k=1..9 at 3 rational probabilities.")
