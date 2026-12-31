from fractions import Fraction as Q
from itertools import combinations
count=0
for p in range(2,9):
    for x in combinations(range(10),p):
        z=[Q(p*(b-a),9) for a,b in zip(x,x[1:])]
        defect=sum(t**-2+2*t-3 for t in z)
        assert defect>=0 and sum(t**-2 for t in z)>=p-3+defect
        for j in range(2,p):
            assert sum(Q(1,(b-a)**2) for a,b in zip(x,x[j:]))>=Q((p-j)**3,(9*j)**2)
        count+=1
print("Exact finite interval tests:", count)
for q in [97,1000,10003]:
    x=list(map(Q,range(q)))
    x.sort()
    for i in range(int(q**.5)):
        x.append(Q(3*i+1,3))
    x.sort()
    u=[b-a for a,b in zip(x,x[1:])]
    assert sum(abs(z-1) for z in u)<=2*int(q**.5)
print("Reinsertion tests passed")
