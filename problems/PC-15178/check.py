def mul(a,b):
    return [[sum(u*v for u,v in zip(r,c)) for c in zip(*b)] for r in a]
def comm(a,b):
    return [[u-v for u,v in zip(r,s)] for r,s in zip(mul(a,b),mul(b,a))]
for n in range(2,19):
    k=[[int(i==j+1)-int(i+1==j) for j in range(n)] for i in range(n)]
    x=[[(i+1)**2*int(i==j) for j in range(n)] for i in range(n)]
    c=comm(comm(x,k),k)
    k2=mul(k,k)
    for i in range(n):
        for j in range(n):
            assert c[i][j]==8*(i==j)+2*k2[i][j]-4*(n+1)*(i==j==n-1)
for m in range(2,12,2):
    for subset in range(1,2**m-1):
        assert any(((subset>>j)^(subset>>(j+1)))&1 for j in range(m-1))
print('Exact virial matrix and exterior parity checks passed.')
