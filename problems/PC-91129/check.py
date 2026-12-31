from itertools import product
x=[10,11,12,13,14,15]
y=[13,22,23]
cost=[[min(a,40-a)]+[abs(a-b) for b in y] for a in x]
def total(assignment):
    return sum(row[j] for row,j in zip(cost,assignment))
value=min(total(f) for f in product(range(4),repeat=6) if all(f.count(j)<=2 for j in (1,2,3)))
for v in product(range(17),repeat=3):
    u=[min([row[0]]+[c+b for c,b in zip(row[1:],v)]) for row in cost]
    if sum(u)-2*sum(v)==value:
        print('optimal cost',value,'dual',u,v)
        break
else:
    raise AssertionError
