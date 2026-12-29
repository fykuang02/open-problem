from fractions import Fraction as Q
from itertools import product
def show(name, squared, flux, sign):
    labels=list(squared)
    assert all(flux(flux(x)) == x for x in labels)
    assert all(squared[flux(x)] == squared[x] for x in labels)
    assert sum(squared[x]*sign(x) for x in labels)==0
    fixed=[x for x in labels if flux(x)==x]
    print(name,"D^2",sum(squared.values()),"fixed",fixed)
    return len(fixed)
f=lambda x: (1-x if x<2 else x)
s=lambda x: (1 if x<2 else -1)
assert show("Ising",{0:1,1:1,2:2},f,s)==1
assert show("neutral stack",{(x,y):1+(x==2) for x,y in product(range(3),range(2))},
            lambda z:(f(z[0]),z[1]),lambda z:s(z[0]))==2
labels=list(product(range(2),repeat=2))
assert show("Abelian",{z:1 for z in labels},lambda z:tuple(1-i for i in z),
            lambda z:(-1)**sum(z))==0
hall=sum(Q(-1,2) for _ in range(2))
assert hall==-1 and Q(5,6)-hall/6==1
print("Abelian Hall",hall,"filling residue",Q(5,6)-hall/6)
