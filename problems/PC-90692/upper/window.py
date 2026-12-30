"""Collect frozen window coefficients via canonical translates of spin sets."""
from pathlib import Path
import sys,time,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from gram import read,gram,R,r0,Counter,defaultdict,require,np,root
from itertools import permutations,product,combinations
from math import lcm
def adjacent(x):
    for i in range(3):
        for a in (-1,1):
            yield tuple(y+(i==k)*a for k,y in enumerate(x))
I=sorted({(0,0,0),(2,0,0),*adjacent((0,0,0))})
S=sorted(set(y for x in I for y in adjacent(x))-set(I))
W=I+S
wmap={q:1<<i for i,q in enumerate(W)}
require(len(I)==8 and len(S)==22)
def mask(q):return sum(wmap[t]for t in q)
def reflect(q,flag):
    if flag=='H_xy':return {(y,x,z)for x,y,z in q}
    return {(int(flag=='E')-x,y,z)for x,y,z in q}
def normalize(sites):
    a,b,c=map(min,zip(*sites))
    return tuple(sorted((x-a,y-b,z-c)for x,y,z in sites))
def images(key):
    for i,j,k in permutations(range(3)):
        for x,y,z in product((1,-1),repeat=3):
            yield normalize([(x*v[i],y*v[j],z*v[k])for v in key])
def copies(shape):
    x,y,z=map(max,zip(*shape))
    for i,j,k in product(range(-2,4-x),range(-2,3-y),range(-2,3-z)):
        total=0
        for a,b,c in shape:
            m=wmap.get((a+i,b+j,c+k))
            if not m:break
            total+=m
        else:yield total
def aggregate(z,heat):
    keys={}
    values=[]
    def add(s,t,v):
        if not v:return
        shape=normalize(s) if s else ()
        if shape not in keys:
            j=len(values)
            group=set(images(shape)) if shape else {shape}
            for key in group:keys[key]=j
            values.append((j,shape,[0]*8))
        values[keys[shape]][2][t]+=v
        return keys[shape]
    norms=Counter()
    for family in ['H_x','H_xy','E']:
        labels,C=gram(z[family])
        labels=list(map(set,labels))
        mirror=[reflect(p,family)for p in labels]
        shift=[reflect(p,'E')for p in labels]
        for i,A in enumerate(labels):
            for j in range(i,len(labels)):
                v=int(C[i,j])*(1 if i==j else 2)
                if not v:continue
                if family!='E':
                    add(A^mirror[j],0,v)
                    continue
                shared=sorted(t for t in (A&labels[j])if not t[0])
                require(len(shared)<=3)
                norms[len(shared)]+=abs(v)
                add(A^reflect(labels[j],'H_x'),0,-v)
                original=A^shift[j]
                for k in range(len(shared)+1):
                    for subset in combinations(shared,k):
                        add(original^set(subset)^reflect(subset,'E'),k,v*(-1)**(len(shared)-k))
        print(family,'classes',len(values),'oriented',len(keys),flush=True)
    rows=[]
    for x,a,c in heat:
        A=set(a)
        row=[add(A|{x},0,c<<46)]
        for k in (1,3,5):
            for p in combinations(adjacent(x),k):row.append(add(A^set(p),(k+7)//2,-c<<46))
        rows.append(row)
    require(all(len(row)==33 for row in rows))
    (root/'heat-rows.json').write_text(json.dumps(rows))
    print('formal',len(values),'oriented',len(keys),flush=True)
    return values,{k:R(norms[k],1<<80)for k in range(4)}
def scales(r0):
    alpha=2*(r0**2+1)/(r0**2-1)
    u,v,w=[(r0**j-1)/(r0**j+1)for j in (2,4,6)]
    coeff=[R(1),alpha,alpha**2,alpha**3,(w+4*v+5*u)/32,(w-3*u)/32,(w-4*v+5*u)/32]
    return coeff
def combine(groups,p,diff):
    coeff=scales(r0)
    val=Counter()
    pc=defaultdict(list)
    for a,b in combinations(W,2):
        pc[tuple(sorted([abs(x-y)for x,y in zip(a,b)],reverse=True))].append(mask((a,b)))
    for k,c in p.items():
        if k==(0,0,0):
            val[0]+=R(c,1<<28)
            continue
        require(k in pc)
        m=len(set(tuple(t*s for t,s in zip(perm,r))for perm in permutations(k)for r in product((-1,1),repeat=3)))
        for j in pc[k]:val[j]+=R(c*m,len(pc[k])*(1<<28))
    for c,a,b in diff:
        require(len(a)==len(b) and len(a)%2==0 and set(a)|set(b)<=set(W))
        require(normalize(b)in images(a))
        val[mask(a)]+=R(c,1<<28)
        val[mask(b)]-=R(c,1<<28)
    count=0;window=0;free=0;pairs=0;charge=0
    for j,shape,f in groups:
        require(f[-1]==0)
        mass=sum(c*n for c,n in zip(coeff,f))/(1<<80)
        if len(shape)==0:
            print('empty',float(mass),flush=True)
            continue
        if len(shape)==2:
            pairs+=1
            continue
        keys=[m for key in set(images(shape))for m in copies(key)] if max(map(max,shape))<=5 else []
        if not keys:
            free+=1
            charge+=abs(mass)
            continue
        require(len(keys)==len(set(keys)))
        count+=len(keys)
        window+=1
        row=mass/len(keys)
        for m in keys:val[m]-=row
    print('windows',window,'copies',count,'terms',len(val),'pairs',pairs,'free',free,'charge',float(charge),flush=True)
    require((window,count,pairs,free)==(7080,170607,146,7463))
    return {k:v for k,v in val.items()if v},charge
def make():
    z,heat,p,diff=read()
    groups,norms=aggregate(z,heat)
    del z
    (root/'aggregates.json').write_text(json.dumps(groups))
    vals,charge=combine(groups,p,diff)
    den=lcm(*(v.denominator for v in vals.values()))
    terms={k:v.numerator*(den//v.denominator)for k,v in vals.items()}
    print('combined l1',sum(map(abs,terms.values()))/den,'bits',den.bit_length(),flush=True)
    (root/'window.json').write_text(json.dumps([list(terms.items()),den,{k:str(v)for k,v in norms.items()},str(charge)]))
    return terms,den,norms
if __name__=='__main__':make()
