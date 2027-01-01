from pathlib import Path
import gzip,json,sys,math
from collections import defaultdict,Counter
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'h6'))
from shapes import shape,embeddings,line,box
def group(j):
    with gzip.open(here/f'corner{j}.json.gz') as f:z=json.load(f)
    d=z['den'];g=defaultdict(list);vac=None
    for (P,Q),n in z['terms']:
        if len(P)!=len(Q) or (not P and vac is not None):raise ArithmeticError('terms')
        if not P:vac=n;continue
        s=tuple(sorted(set(((x>>8)-64,((x>>1)&127)-64) for x in P+Q)))
        dest=box if embeddings(s,box) else line if embeddings(s,line) else shape(s)
        g[dest].append(((tuple(P),tuple(Q)),n))
    if vac is None or d<=0:raise ArithmeticError('unit')
    return g,d,vac
if __name__=='__main__':
    g,one,vac=group(int(sys.argv[1]))
    for k in range(2,7):
        rows=sorted(((sum(abs(n) for m,n in a)*1e6/one,t,len(a)) for t,a in g.items() if len(t)==k and t not in (box,line)),reverse=True)
        print(k,'shapes',len(rows),'terms',sum(u[2] for u in rows),'sum',round(sum(u[0] for u in rows),6),'top',[(round(s,3),t,n) for s,t,n in rows[:3]])
    st=defaultdict(float)
    for s,r in g.items():
        if s in (box,line):continue
        for (P,Q),n in r:
            st[len(s),len(P),len(set(P)-set(Q))]+=abs(n)*1.e6/one
    print('by numsites,deg,offdiag',[(k,round(v,3)) for k,v in sorted(st.items(),key=lambda k:-k[1])[:16]])
