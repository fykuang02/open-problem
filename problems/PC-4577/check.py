from fractions import Fraction as F

# Verify Delta K = P for nonuniform profiles and several seam choices.
for L in (4,7,15):
    c=[F(2+(i%3),3) for i in range(L-1)]
    q=[F(0)]
    for a in c:
        q.append(q[-1]+1/(a*L))
    p=[x-sum(q)/L for x in q]
    raw=[[min(a,b) for b in q] for a in q]
    mean=[sum(row)/L for row in raw]
    for seam in (F(0),F(1,L),F(2)):
        k=L*seam
        for j in range(L):
            u=[(raw[i][j]-mean[i]-mean[j]+sum(mean)/L-k*p[i]*p[j]/(1+k*q[-1]))/L for i in range(L)]
            assert sum(u)==0
            v=[F(0)]*L
            for i,a in enumerate(c+[seam]):
                h=(i+1)%L
                w=L**2*a*(u[i]-u[h])
                v[i]+=w
                v[h]-=w
            assert v==[int(j==i)-F(1,L) for i in range(L)]
    print('L',L,'open, critical and fixed seams verified by exact inversion')
