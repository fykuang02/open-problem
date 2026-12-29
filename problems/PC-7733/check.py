from fractions import Fraction as F
from itertools import permutations
K=[[F(1+(x==s),4) for x in range(3)] for s in range(3)]
for order in permutations(range(3)):
    a,b,c=order
    assert K[b][a]<K[b][b]>K[b][c]
count=0
for i in range(21):
    for j in range(21-i):
        p=[F(i,20),F(j,20),F(20-i-j,20)]
        for u in (1,2):
            for v in range(1,u+1):
                z=sum(p[u:])*sum(p[:v])
                after=0
                for col in K:
                    t=[a*b for a,b in zip(p,col)]
                    after+=sum(t[u:])*sum(t[:v])/sum(t)
                assert after<=4*z
                assert F(3,8)*z+F(1,8)*after<=z
                count+=1
print('reveal orders excluded',6)
print('posterior threshold checks',count)
