from fractions import Fraction as F
from itertools import product, accumulate

count = 0
for path in product(range(4), repeat=7):
    error = max(y-x for i,x in enumerate(path) for y in path[i:])
    a,b = path[0], path[-1]
    if a>=b:
        new = [max(b,x) for x in accumulate(path,min)]
    else:
        new = [a]*(len(path)-1)+[b]
    assert new[0]==a and new[-1]==b
    assert max(abs(x-y) for x,y in zip(path,new)) <= error
    assert all((x-y)*(a-b)>=0 for x,y in zip(new,new[1:]))
    count += 1
print("Monotone endpoint replacements",count)
for t in [F(1,3), F(1,2), F(1)]:
    cumulants=[]
    for j in range(2,8):
        wedge = (-1)**j * 2 * t**j / ((j-1)*j)
        marginal = (-1)**j*2*(t*t**(j-1)/(j-1)-t**j/j)
        assert wedge==marginal
        cumulants.append(str(wedge))
    print("time",t,"cumulants 2 through 7 in lambda units",", ".join(cumulants))
