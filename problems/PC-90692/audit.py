"""Run the independent audit. All caches are optional. Use --fresh for final work."""
import sys,json,hashlib,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import odd as O
import stars
import sum_graphs as SG
from odd import V,Counter,require,root,oddkeys,ceil,scale,N,P,M,U
cache=root/'replay'
cache.mkdir(exist_ok=True)
def row_digest(c):
    return hashlib.sha256(''.join(f'{int(k)} {int(w)}\n'for k,w in sorted(c.items())).encode()).hexdigest()
def checkpoint(name,fn):
    t=time.perf_counter()
    dst=cache/f'{name}.json'
    if dst.exists()and '--fresh'not in sys.argv:
        obj=json.loads(dst.read_bytes())
        c=Counter({int(k):int(v)for k,v in obj['coeff']})
        require(row_digest(c)==obj['sha256'])
    else:
        c=fn()
        tmp=dst.with_suffix('.tmp')
        tmp.write_text(json.dumps(dict(coeff=sorted((int(k),int(w))for k,w in c.items()),sha256=row_digest(c))))
        tmp.replace(dst)
    require(set(c)<=O.oddkeys_set)
    print(name,len(c),round(time.perf_counter()-t,2),row_digest(c),flush=True)
    return c
def assembly(F):
    cand=json.loads((root/'candidate-193.json').read_text())
    base=Counter()
    for s,w in F.items():
        for i in range(7):base[s^(1<<i)]-=w
    for x,y,w in V.even:
        if y:
            base[x]+=w
            base[y]-=w
    for x,y,w in cand['addition']:
        base[x]+=M*w
        base[y]-=M*w
    base[3]-=M*cand['B']
    base[0]-=M*cand['H']
    result=Counter()
    for s,w in base.items():
        for g in V.G:
            result[sum(1<<g[i]for i in V.bits(s))]+=w
    got=Counter({m+(n<<7):w for m,p in V.build(cand).items()for n,w in p.items()})
    require(result==got)
    print("restored even polynomial",len(got),flush=True)
def graph_sum():
    if '--fresh'in sys.argv:SG.run(range(27))
    graph=Counter()
    for j in range(27):
        r=SG.d/f'penalty-{j:02d}.json'
        if not r.exists():SG.run([j])
        a=json.loads(r.read_bytes())
        require(a['graph']==j and len(a['orbit_sum'])==3220)
        g=SG.d/f'graph-{j:02d}.bin'
        require(hashlib.sha256(g.read_bytes()).hexdigest()==a['mass_sha256'])
        graph.update(dict(zip(oddkeys,a['orbit_sum'])))
    return graph
def audit(local=False):
    F,shell=O.central()
    assembly(F)
    num=checkpoint('poly',lambda:O.poly(F)[0])
    den=128*N*(P*U)**18
    odd=Counter()
    for fn in (O.path_rows,O.ring_rows,O.stripped):
        odd.update(checkpoint(fn.__name__,fn))
    for j in range(2):
        odd.update(checkpoint(f'recolor-{j}',lambda:O.recolor(j)))
    cuts=[]
    for j in range(2,8):
        cuts.append(odd.copy())
        odd.update(checkpoint(f'stars-{j}',lambda:stars.stars(j)))
    if local:return
    gs=graph_sum()
    s=SG.scale
    def residual(row):
        return {k:s*num[k]-den*(s*shell[k]+ceil(row[k]*s,scale)+gs[k])for k in oddkeys}
    def deficit(rs):
        w=sum(-z*a.bit_count()for a,z in rs.items()if z<0)
        return sum(z<0 for z in rs.values()),ceil(w,den*s)
    left=residual(odd)
    print('negative, D',deficit(left),row_digest(left),flush=True)
    for j,cut in enumerate(cuts):
        print('remove stars >=',j+2,deficit(residual(cut)),flush=True)
    print('matching He residual',row_digest(left)=='b9ec61c6f5048f41c7c5060beccf921264853762d09e27afc08f65aa428e7c6f')
    require(len(left)==3220 and min(left.values())>=0)
    print('minimum residual x 10^9 rounded down',min(left.values())*10**9//(s*den))
if __name__=='__main__':
    if '--direct'in sys.argv:SG.d=root/'direct-order'
    audit('--local'in sys.argv)
