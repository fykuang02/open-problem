"""Offline translation check by default. Use --archive for the 512-record table."""
from collections import Counter
from itertools import product
from math import pi,log10
from statistics import mean
import sys

def discrete():
    m=13
    ball=(-1,0,1)
    g=[(k*k+7*k+13)%19+1 for k in range(m)]
    for a,b in product(range(m),repeat=2):
        counts=Counter()
        for x,y in product(range(m),repeat=2):
            u=(x-a)%m in (0,1,m-1)
            v=(y-b)%m in (0,1,m-1)
            counts[u,v]+=g[(y-x)%m]
        assert sum(q for (u,v),q in counts.items() if u)==3*sum(g)
        both=sum(g[(b-a+j-i)%m] for i in ball for j in ball)
        assert counts[True,True]==both
    print("169 offset pairs passed the uniform one-point and pair-integral checks")
    for n in (125,216):
        p=4*pi*.3**3/(3*n)
        print("N, stationary match probability, log10 upper tail at 0.1:",n,
              "%.10f"%p, "%.2f"%logbound(.1,p))
def logbound(t,p):
    if t<=p:return 0.
    return -64*(t*log10(t/p)+(1-t)*log10((1-t)/(1-p)))
def summarize(group,n):
    assert len(group)==64
    X=[]
    for r in group:
        cnt=r["counts"]
        h,q,hist,_=r["paths"][0]
        assert h==0 and sum(cnt)==n and min(cnt)>0 and sum(hist)==3000
        z=sum(i*c for i,c in enumerate(hist))
        assert abs(z/3000-sum(q))<1e-5
        X.append([round(q[i]*3000)/(3000*cnt[i]) for i in range(8)])
    u=mean(t for row in X for t in row)
    s=mean(sum(q for q in r["paths"][0][1])/n for r in group)
    p=4*pi*.3**3/(3*n)
    stats=[mean((row[i]-u)*(row[j]-u) for row in X for i in range(8)
                for j in range(8) if (i^j).bit_count()==k) for k in range(4)]
    print("%.3f %3d "%(group[0]['T'],n),
          " ".join("%.7f"%a for a in (s,u,*stats)),
          "%.1f"%logbound(s-1e-6,p))
def archive():
    import json,gzip,hashlib,urllib.request
    root='https://raw.githubusercontent.com/xiaohuang-6/pc-2603-hpc-audit/7394adab798a51878ea1e34c9c7f5bd29497045c/data/'
    def fetch(name):
        with urllib.request.urlopen(root+name,timeout=40) as resp:
            return resp.read()
    manifest=json.loads(fetch('manifest.json'))['files']
    print("T N s u C0 C1 C2 C3 log10P")
    for shard in range(4):
        f="results_%d.json.gz"%shard
        raw=gzip.decompress(fetch(f))
        assert hashlib.sha256(raw).hexdigest()==manifest[f]['raw_sha256']
        records=json.loads(raw)['replicas']
        assert len({r["seed"] for r in records})==128
        for n in (125,216):
            summarize([r for r in records if r['N']==n],n)
if __name__=='__main__':
    discrete()
    if '--archive' in sys.argv:archive()
