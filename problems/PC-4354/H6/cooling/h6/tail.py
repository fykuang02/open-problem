from shapes import *
def compress(o,one,verbose=False):
    groups=defaultdict(list)
    for i in np.flatnonzero(o):
        if i==0:continue
        P,Q=cf.mons[i];s=tuple(sorted(set(((x>>8)-64,((x>>1)&127)-64) for x in P+Q)))
        dest=box if embeddings(s,box) else line if embeddings(s,line) else shape(s)
        groups[dest].append((cf.mons[i],-int(o[i])))
    sums=defaultdict(F)
    for site,rows in groups.items():
        bias=sum(n*(-1)**(len(P)*(len(P)-1)//2) for (P,Q),n in rows if P==Q)
        tot=sum(abs(n) for m,n in rows)
        v=F(5*tot+3*bias,6*one)
        if site in (box,line) or len(site)<=5:
            plus,minus=estimate(site,rows,one,both=True,rowonly=(len(site)==5 and tot*10**6<one))
            v=min(v,(4*plus+minus)/3)
        sums[len(site)]+=v
        if verbose and tot*10**5>one:print(site,len(rows),tot/one,float(v),flush=True)
    if verbose: print('tail',sorted((n,float(k)) for n,k in sums.items()),flush=True)
    return -F(int(o[0]),one)+sum(sums.values())
