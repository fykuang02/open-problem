# State is the uniform superposition of (a,b,a xor b,a) repeated three times.
from itertools import product
labels=[a+2*b+4*(a^b)+8*a for a,b in product(range(2),repeat=2)]
words=[x*273 for x in labels]
def action(x,z):
    pairs=sorted((w^x,-1 if (z&w).bit_count()%2 else 1) for w in words)
    return tuple((a,s*pairs[0][1]) for a,s in pairs)
maps=[]
for i in range(3):
    D={}
    for x,z in product(range(16),repeat=2):
        D.setdefault(action(x<<(4*i),z<<(4*i)),[]).append((x,z))
    maps.append(D)
common=set.intersection(*(set(d) for d in maps))
assert len(common)==4
for d in maps:
    assert all(len(d[c])==4 for c in common)
    assert all(x==0 for c in common for x,z in d[c])
assert len({(x&1,(x>>1)&1) for x in labels})==4
assert all((((x&7).bit_count()%2)==0 and x%2==x>>3) for x in labels)
print('common classes',len(common),'local stabilizer order',len(maps[0][action(0,0)]))
print('equiprobable label support',sorted(labels))
