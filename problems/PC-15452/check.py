"""Degree-four certificate. All tests are exact integers."""
from itertools import combinations_with_replacement, permutations, product

# Independent new coefficients in the ordering used by Qingyun Qian, issue 11073.
A = [8616888, 5371950, 4276906, 151325467, -146573251, -5449579, -8685117, -8487714, 137791114, 142657888, -148279904, -150755891, 421004, -18230965, 15546895, 19761337, -13826507, -1298043, 20186371, -39874127, -754989, -15258460, 13649111, -848790, 190326475, -212352958, 228731415, -10002360, -42801113, 10599985, -21338721, -3592553, 1048372, 35105334, -17215403, 36967349, 17927448, 19097607, 9713112, -27028608, -43765993, -5421948, -1003770, -19038854, -34007370]
P, D = 1809, 2500
scale = 5 * 10**8 * D**4
X = [x for x in range(16) if x.bit_count()%2 == 0]
S = list(range(1,16))
short = [u for u in range(16) if u.bit_count()<=2]

def sig(x,s):
    return 1-2*((x&s).bit_count()%2)
def key(x,s,u):
    return tuple(a.bit_count() for a in (s,u,s&u,x&s&u,x&~s&u))
def moment(x,s):
    k=s.bit_count()
    return sig(x,s)*P**k*(scale//(D**k))
keys=sorted({key(x,s,u) for x,s,u in product(X,S,short)})
assert len(keys)==len(A)==45
data={k:a*(scale//10**8) for k,a in zip(keys,A)}
rows={}
for x,s in product(X,S):
    first=[data[key(x,s,u)] for u in short]
    rem=16*moment(x,s)-sum(first)
    assert rem%5==0
    rows[x,s]=first+[rem//5]*5
    assert sum(rows[x,s])==16*moment(x,s)
for x,y,s in product(X,X,S):
    for j,u in enumerate(short):
        if x&u==y&u:
            assert rows[x,s][j]==rows[y,s][j]

# Flattened matrix for an ordered triple, scaled by 16 scale^2.
def entry(x,y,z,s,t):
    prod=sum(a*c for a,c in zip(rows[x^y,s],rows[x^z,t]))
    return 16*scale*moment(x,s^t)-sig(y,s)*sig(z,t)*prod
M={(x,y,z):[entry(x,y,z,s,t) for s in S for t in S]
   for x,y,z in product(X,repeat=3)}

def test(m):
    h=len(S)
    assert all(m[i*h+j]==m[j*h+i] for i in range(h) for j in range(i))
    old=1
    for k in range(h):
        a=m[k*h+k]
        assert a>0
        for i in range(k+1,h):
            for j in range(k+1,h):
                z=a*m[i*h+j]-m[i*h+k]*m[k*h+j]
                val,r=divmod(z,old)
                assert r==0
                m[i*h+j]=val
        old=a

total=0
for w in combinations_with_replacement(X,4):
    # 24 ordered choices with multiplicity, omitting the fourth index.
    table=[M[p[:3]] for p in permutations(w)]
    test(list(map(sum,zip(*table))))
    total+=1
assert total==330
print("reliability 1809/2500, bias 4309/5000")
print(total,"quartets,",15*total,"positive exact leading minors")
