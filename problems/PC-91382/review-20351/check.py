"""Exact absorption balances on a four-edge graph with an unused chord."""
from fractions import Fraction as F
# A unit square with one side missing, followed by a pendant step.
k = 4
b = [3,2,2,2,3]
for beta in (10,100,1000):
    mat = [[F((beta*(4-b[i])+b[i])*(i==j)-beta*(abs(i-j)==1))
            for j in range(5)]+[F(i==4)] for i in range(5)]
    for i in range(5):
        mat[i] = [x/mat[i][i] for x in mat[i]]
        for j in range(5):
            if i!=j:
                mat[j] = [a-mat[j][i]*c for a,c in zip(mat[j],mat[i])]
    q = [row[-1] for row in mat]
    assert sum(a*x for a,x in zip(b,q)) == 1
    err = max(abs(x-F(1,sum(b))) for x in q)
    assert err <= F(k,beta)
    clock = F(1,beta)+sum((4-a)*x for a,x in zip(b,q))
    assert abs(clock-F(2*k,sum(b))) <= F(1+2*k*k,beta)
    print(beta,'max error',round(float(err),7),'clock',round(float(clock),7))
