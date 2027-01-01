"""Exact finite check of the energy and containing-cell averaging formulas."""
from fractions import Fraction as Q

for n in (13,50,123):
    values=[0]
    for i in range(n):
        values.append(values[-1]+(1 if (i*i+3*i)%11<6 else -1))
    def sample(t):
        x=t*n
        j=int(x)
        return values[j]+(x-j)*(values[min(j+1,n)]-values[j])
    slopes=[]
    for k in range(8):
        w=2**k
        row=[w*(sample(Q(i+1,w))-sample(Q(i,w))) for i in range(w)]
        for coarse in slopes:
            a=len(coarse)
            m=w//a
            dif=Q(0)
            for i,c in enumerate(coarse):
                cell=row[i*m:i*m+m]
                assert sum(cell)==m*c
                assert sum(abs(x-c) for x in cell)**2<=m*sum((x-c)**2 for x in cell)
                dif+=sum((x-c)**2 for x in cell)
            assert dif/w==sum(x*x for x in row)/w-sum(x*x for x in coarse)/a
        slopes.append(row)
    print("grid",n,"all 28 depth pairs verified")
