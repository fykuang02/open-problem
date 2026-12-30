"""Exact Gram aggregation for frozen spin tests."""
from pathlib import Path
import os,sys
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
from coeff import root,Counter,defaultdict,require,R,r0,values
import numpy as np
def sites(name):
    t=tuple(tuple(map(int,x.split(b',')))for x in name.split(b'/'))
    require(len(t)==len(set(t))>0 and all(len(x)==3 and max(map(abs,x))<=1000 for x in t))
    return t
def gram(entries):
    keys=sorted({x for row in entries for x in row})
    j={x:k for k,x in enumerate(keys)}
    require(len(entries)<1024)
    M=np.zeros((len(entries),len(keys)),dtype=np.int64)
    for k,data in enumerate(entries):
        for x,v in data.items():
            require(abs(v)<1<<52)
            M[k,j[x]]=v
    # For base B=2^26 the signed digits and unsigned remainders are <=B.
    # Each dot product has <1024 terms so all partial sums are below 2^62.
    a=(M% (1<<26)).T.copy()
    b=(M>>26).T.copy()
    cross=(a@b.T).astype(object)
    C=(a@a.T).astype(object)+(cross+cross.T)*(1<<26)+(b@b.T).astype(object)*(1<<52)
    require(np.array_equal(C,C.T))
    for i in range(0,len(keys),17):
        for m in (0,i,len(keys)-1):
            require(C[i,m]==sum(int(x)*int(y)for x,y in zip(M[:,i],M[:,m])))
    return list(map(sites,keys)),C
def read():
    z=defaultdict(list)
    heat=[]
    p={};difference=[]
    for row in values():
        if row[0]in (b'E',b'H'):
            n=2 if row[0]==b'H'else 1
            cat=b'_'.join(row[:n]).decode()
            data={x:int(y)for x,y in (v.rsplit(b':',1)for v in row[n:])}
            require(len(data)==len(row)-n and data and cat in ('E','H_x','H_xy'))
            z[cat].append(data)
        elif row[0]==b'T':difference.append((int(row[1]),sites(row[2]),sites(row[3])))
        elif row[0]==b'P':
            x,=sites(row[1])
            require(x not in p and x==tuple(sorted(map(abs,x),reverse=True)))
            p[x]=int(row[2])
        elif row[0]==b'R':
            x,=sites(row[1]);a=sites(row[2]);n=int(row[3])
            require(n and x not in a and len(a)%2==1)
            heat.append((x,a,n))
        elif row[0]in (b'flin',b'fh',b'fg',b'fe'):
            require(int(row[1])=={b'flin':28,b'fh':40,b'fg':34,b'fe':40}[row[0]])
    for cat,rows in z.items():
        labels={x:tuple(sorted(sites(x)))for row in rows for x in row}
        require(all(i>=(j if cat=='H_xy'else 0)for a in labels.values()for i,j,k in a))
        for row in rows:
            sets={labels[x]for x in row}
            require(len(sets)==len(row)and len({len(a)%2 for a in sets})==1)
    return z,heat,p,difference
def sums(z):
    co=Counter()
    for label in ['H_x','H_xy','E']:
        keys,matrix=gram(z[label])
        require(set(map(len,keys))!=set())
        print(label,len(keys),sum(abs(matrix.ravel()))/2**80,flush=True)
        if label!='E':
            co[label]=R(sum(abs(matrix.ravel())),2**80)
        else:
            ids=[{x for x in k if not x[0]}for k in keys]
            for i,ai in enumerate(ids):
                require(len(ai)<=3)
                for j,aj in enumerate(ids):co[len(ai&aj)]+=abs(matrix[i,j])
            for j in range(4):co[j]=R(co[j],2**80)
    return co
if __name__=='__main__':
    z,*_=read()
    print(sums(z))
