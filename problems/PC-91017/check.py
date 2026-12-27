from fractions import Fraction as F
from itertools import combinations
c=F(1,10000)
den=1-704*c*(1+66*c)
assert den>0 and 48*(1+66*c)<60*den and 352*(1+66*c)<400*den
assert 66**2*43<210000*den and 192*(460*c*c+210000*c**4)<F(1,1000)
print('constant margins passed')
def buf(a,m):
    return len(a)>=2*m and not any(a[:m]) and all(a[-m:])
def move(a,b,m):
    # insert at the start of a and remove at the end of b
    assert a[0]==0 and b[-1]==1
    a,b=a[:],b[:]
    a[0]=1
    b[-1]=0
    assert a[1]==0 and b[-2]==1 and a[-1]==1 and b[0]==0
    for i in range(m):
        assert a[i:i+2]==[1,0] and b[len(b)-2-i:len(b)-i]==[1,0]
        a[i:i+2]=[0,1]
        b[len(b)-2-i:len(b)-i]=[0,1]
    assert buf(a,m) and buf(b,m)
counts=[0]*3
for n in range(2,10):
    for occ in combinations(range(2*n),n):
        if 0 in occ or 1 in occ or 2*n-1 not in occ:continue
        z=[int(i in occ) for i in range(2*n)]
        for d in range(4,n+1):
            a,b=z[:d],z[d:]
            for m in [1,2,3]:
                if buf(a,m+1) and buf(b,m+1):
                    move(a,b,m)
                    move(b,a,m)
                    counts[m-1]+=2
assert min(counts)>0
print('two-direction local tests through 18 sites',counts)
