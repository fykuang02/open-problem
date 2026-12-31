# Test edge-pair matching and the cut-energy certificate for two parallel
# paths at each of several successive gates.
from fractions import Fraction as Q
from itertools import product
for a,b in product(range(1,20),repeat=2):
    z=a*b
    w=a*b*b+b*a*a
    matching=min(a,b)
    assert z*z<=2*matching*w
    true=Q(a*b,a+b)
    assert true>=Q(matching,2)
def grid(gates):
    adj={}
    for i,(a,b) in enumerate(gates):
        for t,n in enumerate((a,b)):
            path=[i]+[(i,t,j) for j in range(1,n)]+[i+1]
            for j,(x,y) in enumerate(zip(path,path[1:])):
                adj.setdefault(x,[]).append((y,(i,t,j)))
                adj.setdefault(y,[]).append((x,(i,t,j)))
    return adj
def reach(adj,target,off):
    seen={0};todo=[0]
    while todo:
        x=todo.pop()
        for y,e in adj[x]:
            if y not in seen and e not in off:
                seen.add(y);todo.append(y)
    return target in seen
g=[(3,6),(10,12),(6,9)]
a=grid(g)
for i,(h,k) in enumerate(g):
    for j,m in product(range(h),range(k)):
        e,f=(i,0,j),(i,1,m)
        assert reach(a,len(g),{e}) and reach(a,len(g),{f})
        assert not reach(a,len(g),{e,f})
for i,j in ((0,1),(0,2),(1,2)):
    assert reach(a,len(g),{(i,0,1),(j,1,1)})
print('361 moment and energy checks')
print('minimal pairs',sum(x*y for x,y in g),'matching',sum(min(x,y)for x,y in g))
