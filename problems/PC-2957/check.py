"""Exact finite checks of the two boundary combinatorics."""
from itertools import combinations, product

def pair(xs):
    if not xs:
        yield ()
        return
    for j in range(1,len(xs),2):
        for left in pair(xs[1:j]):
            for right in pair(xs[j+1:]):
                yield ((xs[0],xs[j]),)+left+right

count=0
for m in (2,4,6,8,10):
    for pairing in pair(list(range(m))):
        assert all((i-j)%2 for i,j in pairing)
        # Designate any subset as exterior arcs and other ports as rays.
        # This overtests the signed interval inequality.
        for mask in product((0,1,2),repeat=m//2):
            signs=[(-1)**i for i in range(m)]
            for (i,j),u in zip(pairing,mask):
                if u==2:signs[i]*=-1;signs[j]*=-1
            for i in range(m):
                total=0
                for j in range(i,m):
                    total+=signs[j]
                    b=sum(bool(u) and ((i<=x<=j)!=(i<=y<=j))
                          for (x,y),u in zip(pairing,mask))
                    assert abs(total)<=1+2*b
            count+=1
print("port sign assignments",count)

def components(E):
    g={}
    for i,j in E:
        g.setdefault(i,set()).add(j)
        g.setdefault(j,set()).add(i)
    c=0
    while g:
        c+=1
        stack=[next(iter(g))]
        while stack:
            stack.extend(g.pop(stack.pop(),()))
    return c
def partial(xs):
    if not xs:
        yield ()
        return
    for a in partial(xs[1:]):
        yield ((xs[0],6+xs[0]),)+a
    for i in range(1,len(xs)):
        for a in partial(xs[1:i]+xs[i+1:]):
            yield ((xs[0],xs[i]),)+a
largest=count=0
for bits in product((0,1),repeat=6):
    leads=[i for i in range(6) if bits[i]!=bits[i-1]]
    for exterior in partial(leads):
        a,b=[components(exterior+tuple((i,(i+1)%6) for i in range(6)
                                         if bits[i]==k)) for k in (0,1)]
        largest=max(largest,abs(a-b)); count+=1
assert largest==2
print("one-face switches",count,"maximum component change",largest)
