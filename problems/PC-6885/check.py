from itertools import product
from fractions import Fraction as Q
# FK law on a 3 by 2 free grid. Distinct routes contribute to a horizontal hit.
E=[(i,i+1) for i in (0,1,3,4)]+[(i,i+3) for i in (0,1,2)]
rows=[]
for bits in product(range(2),repeat=len(E)):
    lab=list(range(6))
    for y,(i,j) in zip(bits,E):
        if y:
            lab=[lab[i] if z==lab[j] else z for z in lab]
    rows.append((sum(bits),len(set(lab)),int(bool({lab[0],lab[3]}&{lab[2],lab[5]})),bits))
for q in (3,4):
    for w in (1,2,3):
        a=[w**k*q**l for k,l,h,b in rows]
        def mean(f):
            return Q(sum(m*f(k,h,b)for m,(k,l,h,b) in zip(a,rows)),sum(a))
        p=mean(lambda k,h,b:h)
        cov=mean(lambda k,h,b:k*(h-p))
        terms=[mean(lambda k,h,b:b[j]*(h-p))for j in range(len(E))]
        assert min(terms)>=0 and sum(terms)==cov and cov>0
        info=cov**2/(p*(1-p))
        assert 4*cov**2<=info<=mean(lambda k,h,b:k*k)-mean(lambda k,h,b:k)**2
        print(q,w,'log-odds slope',cov,'binary Fisher',round(float(info),6))
