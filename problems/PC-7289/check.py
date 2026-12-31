from fractions import Fraction as F
from itertools import product

# Two spin-1/2 sites as opposite ends. H=n_left+n_right.
# A is the raising matrix, [H,A]=A, [H,A*]=-A*.
def compose(M,N):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*N)] for row in M]
def adj(M):
    return [list(col) for col in zip(*M)]
def sub(M,N):
    return [[x-y for x,y in zip(a,b)] for a,b in zip(M,N)]
def comm(M,N):
    return sub(compose(M,N),compose(N,M))
basis=list(product([0,1],repeat=2))
H=[[sum(x)*int(x==y) for y in basis] for x in basis]
A=[[int(x==(y[0]+1,y[1])) for y in basis] for x in basis]
B=[[int(x==(y[0],y[1]+1)) for y in basis] for x in basis]
X=sub(compose(adj(A),comm(H,B)),compose(A,comm(H,adj(B))))
assert X==adj(X)
assert X[1][2]==X[2][1]==1
assert not any(map(any,comm(H,compose(adj(A),B))))
print("Hermitian exchange survives, full product derivative vanishes")
# G=[[2,1],[1,3]], q_1=(1,0), q_2=(1,2), D=3, dimensions 4 and 5.
G=[[2,1],[1,3]]
inv=[[F(3,5),F(-1,5)],[F(-1,5),F(2,5)]]
Q=[[1,1],[0,2]]
for r in [3,13,59,101]:
    P=compose(compose(inv,Q),[[F(1,r**7),0],[0,F(1,r**9)]])
    det=P[0][0]*P[1][1]-P[0][1]*P[1][0]
    assert det==F(2,5*r**16)
    assert compose(P,[[P[1][1]/det],[-P[1][0]/det]])==[[1],[0]]
print("exact mixed-current rank and pure first direction verified at four ranges")
