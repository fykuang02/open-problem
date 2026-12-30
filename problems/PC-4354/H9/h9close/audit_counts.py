"""Connect the event, follow-up and mean tables without a simulation."""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
import csv,json,sys
from io import BytesIO
from zipfile import ZipFile
from hashlib import sha256
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from sensitivity import DATA,DIGEST,NAMES,ARMS,PAIRS,chain_units,SCALE,require
def rows(name):
    with (root/(name+'.csv')).open(newline='') as f:return list(csv.DictReader(f))
def key(e):return int(e['rep']),e['tag'],int(e['index'])

def mark(e,z):return (*key(e),int(e[z]))
def main():
    r=rows('first_sweeps')
    items={key(e):e for e in r}
    keys={(rep,arm+'_'+b,i) for rep in (0,1) for arm in ('Early','Uniform','Magnetic','Density','Release') for b in NAMES.values() for i in range(16)}
    require(set(items)==keys and len(r)==480,'coverage')
    D=Counter({key(e):int(e['wrong']) for e in r if int(e['wrong'])})
    events=json.loads((root/'events.json').read_bytes())
    verify=rows('certified')
    require(Counter(map(key,events))==D and Counter(map(key,verify))==D,'event counts')
    require(sum(int(e['tests']) for e in r)==72656,'comparisons')
    for w,e in zip(verify,events,strict=True):
        require(mark(w,'proposal')==mark(e,'z') and all(int(w[k])==e[k] for k in ('spin','i','j')),'ids')
        require(int(items[key(e)]['seed'])==e['seed'],'seed')
        L,H=int(w['lower_1e12']),int(w['upper_1e12'])
        require(L<=H and (L>0 or H<0) and bool(int(w['decision']))==(L>0)==(e['fresh']>0)!=(e['incremental']>0),'comparison')
    print('First sweep',len(r),'chains',len(events),'disputed moves on',len(D),'chains')
    print('Main comparison disputes',sum(x for k,x in D.items() if k[1].split('_')[0] in ARMS))
    more=rows('after_flagged')+rows('after_others')
    require(len(more)==len(set(mark(e,'sweep') for e in more))==610,'second pass coverage')
    expected={(r,t,i,2) for r,t,i in keys}|{(r,t,i,s) for r,t,i in D for s in (*range(3,14),770,2689)}
    require({mark(e,'sweep') for e in more}==expected,'follow-up grid')
    for group,cond in [('all sweep 2',lambda s:s==2),('flagged 3-13',lambda s:3<=s<=13),('flagged 770,2689',lambda s:s in (770,2689))]:
        ss=[e for e in more if cond(int(e['sweep']))]
        count=sum(int(e['proposals']) for e in ss)
        require(all(int(e['differences'])==0 and int(e['seed'])==int(items[key(e)]['seed']) for e in ss),'later records')
        print(group,len(ss),'sweeps',count,'comparisons, max log error %.9g'%max(float(e['max_log_error']) for e in ss))
    raw=DATA.read_bytes()
    require(sha256(raw).hexdigest()==DIGEST,'energy file')
    smallest=F(2)
    with ZipFile(BytesIO(raw)) as z:
        for rep in range(2):
            for arm in ARMS:
                d={}
                for k,b in NAMES.items():
                    tag=arm+'_'+b
                    a=chain_units(z,f'pure{rep}__'+tag)
                    keep=[x for i,x in enumerate(a) if (rep,tag,i) not in D]
                    d[k]=F(sum(keep),len(keep)*SCALE)
                    if k=='S':print('run',rep,arm,'retained Stripe',len(keep),end=' ')
                    else:require(len(keep)==16,'only Stripe flagged')
                for ab in PAIRS:
                    x=d[ab[0]]-d[ab[1]]
                    require((x>0 if ab!='CS' else x<0) if arm=='Uniform' else (x<0 if ab!='CS' else x>0),'reversal')
                    print(ab,'%.9f'%x,end=' ')
                    smallest=min(smallest,abs(x))
                print()
    print('Smallest retained gap',smallest)
if __name__=='__main__':main()
