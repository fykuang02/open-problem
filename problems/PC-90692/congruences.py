"""Enumerate all nontrivial congruences in the 25-site ball by displacement."""
from pathlib import Path
import sys,os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify import B,G,norm,product,bits,require
from collections import Counter,defaultdict
def displacements():
    for i,j,k in product(range(5),repeat=3):
        if 0<i+j+k<=4 and i>=j>=k:
            d=i,j,k
            matches={n:B.index(y)for n,x in enumerate(B)if (y:=tuple(a+b for a,b in zip(x,d)))in B}
            yield d,matches
def classes():
    table={}
    def orbit(m):
        if m not in table:
            r=bits(m)
            maps={sum(1<<g[i]for i in r)for g in G}
            base=min(maps)
            table.update(dict.fromkeys(maps,base))
        return table[m]
    parent={}
    def key(i):
        while parent.setdefault(i,i)!=i:i=parent[i]
        return i
    for d,f in displacements():
        if len(f)<2:continue
        ids=sorted(f)
        for m in range(1,1<<len(f)):
            if m.bit_count()%2:continue
            a=sum(1<<ids[j]for j in bits(m))
            b=sum(1<<f[ids[j]]for j in bits(m))
            x,y=key(orbit(a)),key(orbit(b))
            if x!=y:parent[max(x,y)]=min(x,y)
    return [(key(t),t)for t in sorted(parent)if key(t)!=t]
if __name__=='__main__':
    print('intersections',[(d,len(v))for d,v in displacements()])
    pairs=classes()
    print('all',len(pairs),Counter(x.bit_count()for x,y in pairs),len({i for p in pairs for i in p}))
