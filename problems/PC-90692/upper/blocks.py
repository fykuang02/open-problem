"""Integer Gram lookups, shell orbits, and incident-edge data."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from window import I,S,W,require,np,mask,adjacent,root
from local import group
from gram import sites
from coeff import values
tip=(2,0,0)
little=sorted(set(I)-{tip})
inner_shell=sorted(set(x for y in little for x in adjacent(y))-set(little))
require(len(inner_shell)==18 and set(inner_shell)-set(S)=={tip})
def edges(I):
    return {tuple(sorted((x,y)))for x in I for y in adjacent(x)}
outer=edges(I)-edges(little)
require(len(outer)==5 and len(edges(I))==41 and len(edges(little))==36)
def bit_table(targets):
    v=np.zeros(1<<len(targets),dtype=np.int32)
    for j,k in enumerate(targets):
        v[1<<j:2<<j]=v[:1<<j]|k
    return v
def move(v,a):
    lo=bit_table(a[:11])
    hi=bit_table(a[11:])
    return lo[v&2047]|hi[v>>11]
def orbits(pts):
    return [[1<<pts.index(q) for q in h] for h in group(pts,pts==inner_shell)]
def representatives():
    w=np.arange(1<<21,dtype=np.int32)
    for p in orbits(S):
        v=move(w,p)
        w=w[(w<=v)&(w<=(v^((1<<22)-1)))]
    require(len(w)==271632)
    return w
def mirror(q,label):
    x,y,z=q
    return dict(y=(x,-y,z),yz=(x,z,y),xy=(y,x,z))[label]
def raw(rows):
    for row in rows:
        if row[0]==b'fb':
            require(int(row[1])==9)
        if row[0]==b'plane':
            label=row[1].decode()
            require(label in ('y','yz','xy'))
            big=label!='xy'
            pts=S if big else inner_shell
            require(sorted(sites(row[2]))==(I if big else little))
            fixed=[q for q in pts if mirror(q,label)==q]
            side=sites(row[3])
            height=lambda t:dict(y=t[1],yz=t[1]-t[2],xy=t[0]-t[1])[label]
            require(all(height(t)>0 for t in side)or all(height(t)<0 for t in side))
            core=I if big else little
            require(sorted(mirror(t,label)for t in core)==core)
            require(all(height(x)*height(y)>=0 for x,y in edges(core)))
            both=list(side)+[mirror(q,label)for q in side]
            require(sorted(both+fixed)==pts)
            g=bit_table([1<<pts.index(q)for q in both])
            lookup=np.zeros(1<<len(pts),dtype=np.int64)
            seen=set()
            lim=0;size=1<<len(side)
        elif row[0]==b'B':
            C=sites(row[1])if row[1]!=b'-'else ()
            require(set(C)<=set(fixed)and len(set(C))==len(C))
            v=sum(1<<pts.index(q)for q in C)
            require(v not in seen)
            seen.add(v)
            a=[list(map(int,next(rows)))for _ in range(size)]
            require(all(len(t)==int(row[2])for t in a))
            cap=max(sum(k*k for k in t)for t in a)
            # Every partial dot product is bounded by cap by Cauchy-Schwarz.
            require(cap*(16 if big else 96)<1<<63)
            lim=max(lim,cap)
            b=np.asarray(a,dtype=np.int64)
            lookup[g|v]=(b@b.T).ravel()
            if len(seen)==dict(y=272,yz=6,xy=5)[label]:
                print('plane',label,len(seen),'raw max',lim,flush=True)
                yield label,lim,lookup
def data(reps):
    y=np.zeros(len(reps),dtype=np.int64)
    x=np.zeros(1<<18,dtype=np.int64)
    bound=0;seen=set()
    for label,lim,lookup in raw(values()):
        require(label not in seen)
        seen.add(label)
        if label=='xy':
            words=np.arange(1<<18,dtype=np.int32)
            pts=inner_shell
            target=x
        else:
            bound+=lim
            require(bound*16<1<<63)
            words=reps
            pts=S
            target=y
        mask=(1<<len(pts))-1
        for p in orbits(pts):
            w=move(words,p)
            target+=lookup[w]
            target+=lookup[w^mask]
    require(seen=={'y','yz','xy'})
    # V(E_b[Y'(b')/V']) has two terms for the missing spin.
    proj=move(reps,[1<<inner_shell.index(q)if q in inner_shell else 0 for q in S])
    x0=x[proj];x1=x[proj|(1<<inner_shell.index(tip))]
    nbr=[S.index(q)for e in outer for q in e if q!=tip]
    agree=sum(1-((reps>>k)&1)for k in nbr)
    require(len(nbr)==5)
    return y,x0,x1,agree
def energies():
    a=np.arange(256,dtype=np.int32)
    base=np.zeros(256,dtype=np.int32)
    nbr=[0]*8
    for p,q in edges(I):
        if p in I and q in I:
            base+=1-(((a>>I.index(p))^(a>>I.index(q)))&1)
        else:
            if q in I:p,q=q,p
            nbr[I.index(p)]|=1<<S.index(q)
    require(max(base)==7 and sum(z.bit_count()for z in nbr)==34)
    return base,np.asarray(nbr,dtype=np.int32)
def build():
    w=representatives()
    y,t0,t1,n=data(w)
    print('reps',len(w),'max',max(abs(y)),max(abs(t0)),max(abs(t1)),flush=True)
    np.savez(root/'blocks.npz',reps=w,y=y,t0=t0,t1=t1,n=n)
if __name__=='__main__':build()
