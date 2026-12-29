from itertools import product
from fractions import Fraction as F

for L in range(5,12):
    for s in product((0,1),repeat=L):
        t=s+s
        for p in range(2,5):
            runs=sum(all(t[i:i+p+1]) for i in range(L))
            ends=sum(t[i:i+2]==(1,0) for i in range(L))
            assert sum(s)<=p*ends+runs
print('cyclic count: all lengths 5 through 11, p=2,3,4')
q=F(1,2)
M=(1+q)/(1-q)**2
for R in (6,9,12):
    E=[[F(0) for _ in range(5)] for _ in range(5)]
    E[0][0]=1
    for x in range(-R,R+1):
        for y in range(abs(x)-R,R-abs(x)+1):
            j=int(abs(x)+abs(y)<=2)
            for k in range(4,0,-1):
                for i in range(j,k+1):
                    E[k][i]+=q**(x+R)*E[k-1][i-j]
    for k in range(1,5):
        assert sum(E[k])>=q**(k*(k-1)//2)
        for a in (1,2):
            assert sum(E[k][a:])<=M**k*q**((R-2)*a)
    print('radius',R,'scaled two-defect mass %.7f'%float(E[2][2]/sum(E[2])/q**(2*(R-2))))
