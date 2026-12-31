"""Check four-turn insertions and detection, including both horizontal orientations."""
from itertools import product

def rot(w,r):
    return [(x+r)%4 for x in w]
def points(w):
    z=0
    p=[z]
    for d in w:
        z+=1j**d
        p.append(z)
    return p

def good(w,k):
    p=points(w)
    return all(x not in p[max(0,i-k):i] for i,x in enumerate(p))

def flip(w):
    return [(2-i)%4 for i in w]

k=4
turns=[]
for t in product(range(4),repeat=8):
    p=points(t)
    if (p[-1]==5+1j and len(set(p))==9 and
            min(q.real for q in p)==0 and max(q.imag for q in p)==1):
        turns.append(t)
assert len(turns)>3
def connector(ts):
    c=[]
    for i,t in enumerate(ts):
        c+=[i]+rot(t,i)
    return c+[0]
a=connector(turns[:4])
b=flip(connector(turns[-4:]))
for t in product(turns[:3],repeat=4):
    c=connector(t)
    assert points(c)[-2]==0 and good(c,k)
count=0
for w in product(range(4),repeat=k):
    p=points(w)
    if not (len(set(p))==k+1 and max(x.real for x in p)==p[-1].real):
        continue
    v=list(w)+a+[0]*k+[1]*k+b+[2]*k
    assert good(v,k)
    off=0
    for start,c in ((k,a),(k+len(a)+2*k,b)):
        p=points(v[off:])
        j=next(i for i,x in enumerate(p) if x in p[:i])+off
        assert j-len(c)<=start<j
        off=start+len(c)
    count+=1
print("eligible turns",len(turns),"independent four-turn tests",3**4,"two replacements",count)
