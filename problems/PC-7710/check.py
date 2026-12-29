from itertools import combinations
def masks(n):
    return [sum(1<<i for i in x) for x in combinations(range(5),n)]
def block(m,n):
    states=[a+32*b for a in masks(m) for b in masks(n)]
    d=len(states)
    R=[[0]*d for _ in range(d)]
    B=[]
    for i,z in enumerate(states):
        occ=[(z>>j&1)+(z>>(5+j)&1) for j in range(5)]
        B.append(sum(occ[0]+q-occ[0]*q for q in occ[1:]))
        R[i][i]=-sum((occ[0]==1)+(q==1) for q in occ[1:])
        for s in (0,5):
            for j in range(s+1,s+5):
                if ((z>>s)^(z>>j))&1:
                    mid=(z>>(s+1))&((1<<(j-s-1))-1)
                    R[i][states.index(z^(1<<s)^(1<<j))]=(-1)**(1+bin(mid).count('1'))
    return R,B

def certify(A):
    d=len(A)
    prev=1
    for i in range(d):
        g=A[i][i]
        assert g>0
        for j in range(i+1,d):
            for k in range(j,d):
                h,r=divmod(g*A[j][k]-A[i][j]*A[i][k],prev)
                assert r==0
                A[j][k]=h
        prev=g
    return d
total=0
count=0
for m in range(6):
    for n in range(6):
        R,B=block(m,n)
        A=[[100000*r+(235581*B[j] if i==j else 0) for j,r in enumerate(row)] for i,row in enumerate(R)]
        if m==n and m in (0,5):
            assert A==[[0]]
            continue
        assert A==[list(row) for row in zip(*A)]
        total+=certify(A)
        count+=1
assert total==1022
print('W = 235581/100000, U = 8, t = 1')
print('strictly positive blocks:',count,'positive leading minors:',total)
print('isolated zero modes: empty and full')
