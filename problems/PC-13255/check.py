"""Integer graph reductions and exhaustive small-window decoder checks."""
from itertools import combinations, product

def graph(x,flipped):
    return (-1)**(((x&((x>>1)|((x&1)<<6))).bit_count())+flipped*x.bit_count())

tests=0
for pair in combinations(range(7),2):
    mask=sum(1<<i for i in pair)
    for u,v in product(range(2),repeat=2):
        red={}
        for x in range(128):
            for y in range(128):
                if (x^y)&~mask:
                    continue
                key=x&mask,y&mask
                red[key]=red.get(key,0)+graph(x,u)*graph(y,v)
        assert len(red)==16
        assert all(val==(32 if a==b and u==v else 0) for (a,b),val in red.items())
        tests+=1
print("integer two-site reductions including cross terms",tests)

def marginal(indices):
    counts={}
    for bit in range(2):
        for keys in product(range(2),repeat=4):
            record=sum(([bit^key,key] for key in keys),[])
            output=tuple(record[j] for j in indices)
            counts[output]=counts.get(output,0)+1
    return len(counts)==2**len(indices) and len(set(counts.values()))==1

cache={}
def uniform(indices):
    if indices not in cache:
        cache[indices]=marginal(indices)
    return cache[indices]

for w in range(1,10):
    anchors=[(6*w+4)*i+2*w for i in range(4)]
    for depth in range(1,w//2+2):
        pos=sum(([x-depth+1,x+depth] for x in anchors),[])
        windows={tuple(j for j,x in enumerate(pos) if l<=x<l+w)
                 for l in range(anchors[-1]+2*w+2)}
        assert all(uniform(a) for a in windows)
        every=all(uniform(tuple(sorted(set(a+b)))) for a,b in product(windows,repeat=2))
        assert every==(2*depth>w)
    print(f"w={w} first complete pair mixing depth={depth}")
