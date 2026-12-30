"""Prove exact rank of the whole even congruence space by two modular minors.

All arguments concern finite-dimensional rational linear algebra. A nonzero
modular minor proves a nonzero rational minor. Each upper-rank comparison is
an exact heat-bath identity before reduction.
"""
from pathlib import Path
import sys,os,json
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
from congruences import classes,displacements
from verify import B,C,S,G,nb,bits,norm,adj,P,U,require,np,root,sign,congruent
p=65537
def eliminate(rows,n):
    saved={}
    for v in rows:
        r=v%p
        for j,z in saved.items():
            if r[j]:r=(r-r[j]*z)%p
        if not np.any(r):continue
        k=int(np.flatnonzero(r)[0])
        saved[k]=(r*pow(int(r[k]),-1,p))%p
        if len(saved)==n:break
    return len(saved)
def single():
    co=[]
    for k in (1,3,5):
        val=0
        for s in range(64):
            a=s.bit_count()
            r=pow(P,6-a,p)*pow(U,a,p)%p
            t=pow(P,a,p)*pow(U,6-a,p)%p
            val+=((r-t)*pow((r+t)%p,-1,p)%p)*(-1)**((s%(1<<k)).bit_count())
        co.append((val*pow(64,-1,p))%p)
    return co
def constraints(pairs):
    table={}
    offset={v:i for i,(u,v)in enumerate(pairs)}
    representatives={v:u for u,v in pairs}
    require(len(representatives)==len(pairs) and not any(k in representatives for k,_ in pairs))
    def canonical(m):
        if m not in table:
            k=bits(m)
            images={sum(1<<g[i]for i in k)for g in G}
            table.update(dict.fromkeys(images,min(images)))
        return table[m]
    def add(v,x,y,k):
        a,b=canonical(x),canonical(y)
        require(representatives.get(a,a)==representatives.get(b,b))
        for m,z in ((x,-k),(y,k)):
            if (j:=offset.get(canonical(m)))is not None:v[j]+=z
    coef=single()
    for delta,shift in displacements():
        ids=sorted(shift)
        def move(x):return sum(1<<shift[i]for i in bits(x))
        for i in ids:
            if i>=7 or shift[i]>=7:continue
            near=[j for j in ids if adj(B[i],B[j])]
            require(len(near)==6)
            toggles=[]
            for s in range(64):
                if s.bit_count()%2:
                    a=(1<<i)+sum(1<<near[j]for j in bits(s))
                    toggles.append((a,move(a),coef[s.bit_count()//2]))
            for t in range(1<<len(ids)):
                if t.bit_count()%2 or not (t>>ids.index(i))&1:continue
                a=sum(1<<ids[j]for j in bits(t))
                b=move(a)
                row=np.zeros(len(pairs),dtype=np.int64)
                add(row,a,b,1)
                for u,v,c in toggles:add(row,a^u,b^v,-c)
                yield row
def independent(data):
    # Use deterministic shell words, without a test for orbit independence.
    states=(np.arange(256,dtype=np.int64)*98761)%(1<<18)
    values=np.zeros((128,len(states)),dtype=np.int64)
    base=[pow(P,j,p)*pow(U,6-j,p)%p for j in range(7)]
    for b in (0,1):
        row=[np.ones(len(states),dtype=np.int64)]
        for neighbors in nb:
            i=b+np.bitwise_count(states&neighbors)
            x=np.array(base,dtype=np.int64)
            a=x[6-i];z=x[i]
            row=[r*(a+z)%p for r in row]+[r*(a-z)%p for r in row]
        values[::2]+=np.array(row)
        values[1::2]+=(-1)**b*np.array(row)
    for x,y,w in data:
        r=np.zeros(len(states),dtype=np.int64)
        for g in G:
            for m,s in ((x,1),(y,-1)):
                a=sum(1<<g[i]for i in bits(m))
                r+=s*values[a&127]*sign[states&(a>>7)]
        yield r
if __name__=='__main__':
    require(all(p%k for k in range(2,257)))
    pairs=classes()
    data=json.loads((root/'candidate-193.json').read_bytes())['addition']
    require(all(w and congruent(x,y)for x,y,w in data))
    print('congruence forest',len(pairs),'heat bath residues',single(),flush=True)
    low=eliminate(independent(data),len(data))
    print('independent selected rows',low,flush=True)
    cut=eliminate(constraints(pairs),len(pairs)-low)
    print('kernel rank at least',cut,'upper bound',len(pairs)-cut,flush=True)
    require(low==len(pairs)-cut)
