"""Independent check for the histogram on small widths, with no C or bit updates.
An interval whose internal spacings are all at most three is a seed.
Otherwise identify all possible last joins by positions of long spacings.
"""
from collections import Counter
from functools import lru_cache
from pathlib import Path
from itertools import product
import runpy
api=runpy.run_path(str(Path(__file__).with_name("verify.py")))
@lru_cache(None)
def excursions(word):
    start=set(word)
    l=r=0
    for step in range(2*(word[-1]+1)):
        if not start: return l,r
        l=max(l,step-min(start))
        r=max(r,max(start)-word[-1])
        survive={i for i in start if i+1 in start or i+3 in start}
        births={i+1 for i in start if i-2 in start and i+1 not in start}
        start=survive|births
    assert not start
    return l,r

@lru_cache(None)
def count(word):
    gaps=[(i,word[i]-word[i-1]-1) for i in range(1,len(word)) if word[i]-word[i-1]>=4]
    if not gaps:return 1,word[-1]+4-len(word)
    total=0
    for i,g in gaps:
        u,v=word[:i],tuple(x-word[i] for x in word[i:])
        if excursions(u)[1]+2<g or excursions(v)[0]+2<g:continue
        total+=count(u)[0]*count(v)[0]
    return total,word[-1]+4-len(word)-sum(max(g-6,0) for _,g in gaps)

def check(W=16):
    hist=Counter()
    for w in range(1,W+1):
        for interior in product([0,1],repeat=max(0,w-2)):
            word=tuple(i for i,b in enumerate((1,)+interior+((1,) if w>1 else ())) if b)
            mult,z=count(word)
            if mult:
                left,right=excursions(word)
                hist[w,left,right,len(word),z]+=mult
    assert dict(hist)==api["load_rows"](W)
    print("Small exhaustive comparison through W =",W,"rows",len(hist),"trees",sum(hist.values()))
if __name__=="__main__":
    assert __debug__, "Run without optimization"
    check()
