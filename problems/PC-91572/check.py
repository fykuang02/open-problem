from fractions import Fraction as F
from functools import lru_cache
from math import comb
r=[F(x,10000) for x in [8100,7516,7137,6431,4892]]
B=F(699,250)
ratios=[3*r[0],1/r[0]+2*r[1]]+[1/r[j]+r[1]+r[j+1] for j in range(1,4)]+[1/r[4]+r[1]]
assert max(ratios)<B
a=F(497,1000)
assert 1+B*B<((1+a)/(1-a))**2
J=130
assert a**(J+1)/(1-a)<F(1,2)**J
@lru_cache(None)
def walk(path,n):
    if not n:return int(len(path)==1)
    if len(path)-1>n:return 0
    x,y=path[-1]
    nxt=((x,y+1),(x,y-1),(x+(-1)**((x+y)%2),y))
    return (walk(path[:-1],n-1) if len(path)>1 else 0)+sum(walk(path+(p,),n-1) for p in nxt if p not in path)
M=[walk(((0,0),),2*j) for j in range(9)]
A=[sum((-1)**i*2**(j-i)*(comb(j+i,2*i)+comb(j+i-1,2*i))*M[i] for i in range(j+1)) for j in range(1,9)]
assert A==[1,-1,1,-1,1,-7,1,-1]
print("Maximum weighted row ratio",max(ratios))
print("Moments",M)
print("New/old remainder budget at order 130",float(a**(J+1)/(1-a)*2**J))
