"""Exact five-site witness. Standard library only. No optimization or tolerance."""
from fractions import Fraction as Q

def unit(d):
    return [[int(i == j) for j in range(d)] for i in range(d)]

def kron(a, b):
    return [[x*y for x in row for y in r] for row in a for r in b]

def mul(a, b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]

def lin(*terms):
    return [[sum(w*M[i][j] for w,M in terms) for j in range(32)] for i in range(32)]

I=unit(2)
X=[[0,1],[1,0]]
Z=[[1,0],[0,-1]]

def word(j,*letters):
    a=[[1]]
    for M in [I]*j+list(letters)+[I]*(5-j-len(letters)):
        a=kron(a,M)
    return a

def matrix(d,sign,data):
    M=[[0]*d for _ in range(d)]
    for a in range(d):
        for b in range(a+(sign<0),d):
            if (a^b).bit_count()%2==0:
                M[a][b]=next(data)
                M[b][a]=sign*M[a][b]
    return M

def positive(M):
    assert M==[list(c) for c in zip(*M)]
    A=[row[:] for row in M]
    previous=1
    for i in range(len(M)):
        pivot=A[i][i]
        assert pivot>0
        for k in range(i+1,len(M)):
            for j in range(i+1,len(M)):
                A[k][j],rem=divmod(pivot*A[k][j]-A[k][i]*A[i][j],previous)
                assert rem==0
        previous=pivot
    return previous

# Endpoints written as 100*g. Matrix entries are in units 1/10000.
cert={
    100: [-2263, 702, 1546, -2196, 2240, 1392, -2972, 594, -3175, -873, -507, -999, -1435, 1, 186, -1409, -2341, 675, 1405, 117, -1333, 836, 557, -1477, -1775, 760, 1453, -626, 982, -4676, 572, 1434, 101, -950, 725, 919, -4757, 174, 1111, -365, -520, 1080, 1981, 373, 616, -481, 321, -1660, 1903, 140, 902, -789, 251, -1440, 1432, 118, 801, 302, -522, 1317, -42, 737, 74, -683, -1741, 391, -65, -630, -1214, 1026, 247, -246, -1520, -1339, -367, -1083, -1733, -688, 6, -99, -381, -725, -3, 172],
    118: [-2251, 763, 1493, -2230, 2192, 1433, -3099, 482, -3316, -827, -469, -788, -1453, -75, 184, -1375, -2217, 707, 1560, 29, -1356, 978, 749, -1379, -1777, 827, 1445, -680, 965, -4505, 598, 1468, 86, -1002, 876, 987, -4530, 216, 1137, -446, -354, 1118, 1932, 405, 888, -406, 173, -1346, 1952, 139, 1006, -710, 171, -1123, 1317, -191, 874, 355, -363, 1157, -160, 845, 222, -605, -1696, 270, -8, -732, -1191, 1204, 375, -283, -1367, -1150, -162, -1113, -1549, -546, 46, -62, -341, -622, -8, 167],
}
U=lin(*[(1,word(j,Z)) for j in range(5)],*[(1,word(j,X,X)) for j in range(4)])
for k,values in cert.items():
    data=iter(values)
    A=matrix(8,-1,data)
    B=matrix(16,1,data)
    assert list(data)==[]
    bound=max(sum(map(abs,r)) for r in A)
    assert bound<=6400
    G=kron(kron(I,A),I)
    M=lin((100*k-80,unit(32)),(-100*k,word(1,Z)),(-100*k,word(1,X,X)),
          (10000,word(1,Z,X,X)),(1,mul(U,G)),(-1,mul(G,U)),
          (1,kron(I,B)),(-1,kron(B,I)))
    determinant=positive(M)
    print('100g',k,'row bound / 10000',bound,'positive leading minors',len(M),
          'determinant digits',len(str(determinant)))
cost=4*Q(16,25)**2*(Q(59,50)*(3*5+4*6)+5*7)
assert cost<140
print('double commutator upper bound',cost,'susceptibility floor',Q(1,125)**2/140)
