from fractions import Fraction as F
from math import log2
for N in [1,2,7,19,80,1001]:
    leaves=[(i*i+7*i+1)%31 for i in range(4**5)]
    masses=[F(N*a,sum(leaves)) for a in leaves]
    remainders=masses[:]
    selected=depth=layers=0
    for j in range(5,-1,-1):
        new=sum(int(a) for a in remainders)
        selected+=new
        assert selected==sum(int(a) for a in masses)
        depth+=j*new
        if j:
            layers+=selected
        def merge(v):
            return [sum(v[i:i+4]) for i in range(0,len(v),4)]
        remainders=merge([x-int(x) for x in remainders])
        masses=merge(masses)
    assert selected==N and depth==layers
    print("N=%d depth sum=%d"%(N,depth))
for N in range(1,4097):
    m=int(log2(N))
    deficit=sum(F(N%2**j,N) for j in range(1,m+1))
    assert deficit<2
print("unit segment, cumulative floor loss < 2 for N up to 4096")
