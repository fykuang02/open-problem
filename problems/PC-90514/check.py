"""All possible active four-terminal edge and star products up to rank budget."""
from collections import Counter
from functools import lru_cache
from itertools import combinations,combinations_with_replacement

empty=tuple(range(4))
identity=(empty,empty)
pieces=list(combinations(range(4),2))+list(combinations(range(4),3))+[empty]
def block(indices):
    return tuple(min(indices) if i in indices else i for i in empty)
def local(term):
    if len(term)==2:return Counter([(block(term),empty),(empty,block(term))])
    out=Counter()
    for bits in range(1<<len(term)):
        p=block([x for j,x in enumerate(term) if bits>>j&1])
        q=block([x for j,x in enumerate(term) if not(bits>>j&1)])
        out[p,q]+=1
    return out
@lru_cache(None)
def join(p,q):
    z=list(p)
    for i,j in enumerate(q):
        if i==j:continue
        a,b=z[i],z[j]
        if a==b:return None
        z=[b if x==a else x for x in z]
    return tuple(z)
@lru_cache(None)
def table(indices):
    if not indices:return Counter({identity:1})
    out=Counter()
    for (p,q),a in table(indices[:-1]).items():
        for (s,t),b in local(pieces[indices[-1]]).items():
            l,r=join(p,s),join(q,t)
            if l is not None and r is not None:out[l,r]+=a*b
    return out
def score(p,q):
    return int(p[0]==p[1] and q[0]!=q[1])*(int(p[2]==p[3])-int(q[2]==q[3]))
for k in range(5):
    vals=[]
    for ix in combinations_with_replacement(range(len(pieces)),k):
        value=sum(count*score(p,q) for (p,q),count in table(ix).items())
        assert value>=0,(ix,value)
        vals.append(value)
    print('pieces',k,'cases',len(vals),'positive',sum(v>0 for v in vals))
print('PASS')
