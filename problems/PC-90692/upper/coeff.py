"""Read Liu #13389 integer data and bound frozen coefficient norms."""
import lzma,hashlib
from fractions import Fraction as R
from collections import Counter,defaultdict
from itertools import product,permutations
from pathlib import Path
root=Path(__file__).resolve().parent
r0=R(626,401)
def require(b):
    if not b:raise ArithmeticError("failed numerical check")
def values():
    digest=hashlib.sha256()
    with lzma.open(root/'cert8_626_401.txt.xz','rb')as stream:
        for line in stream:
            digest.update(line)
            if line.startswith(b'#')or not line.strip():continue
            yield line.split()
    require(digest.hexdigest()=='3fbcb26ee9aa99ecdcf39b4a42953b588972f4e8e0a90ce2887b49eb7f40e4bf')
def norms():
    rows=values()
    data=Counter()
    f={}
    kernel={}
    interior=None
    blocks=defaultdict(int)
    shape=Counter()
    counts=Counter()
    for row in rows:
        name=row[0].decode()
        counts[name]+=1
        if name in ('flin','fg','fe','ff','fh','fb'):f[name]=1<<int(row[1])
        elif name=='def':
            require(row[1:]==b'1 1831/2000 7289/10000 4361/10000 -29/80 17/250 309/2500 1133/5000 849/100 141/25 5'.split())
        elif name=='r':require(R(int(row[1]),int(row[2]))==r0)
        elif name=='longcert':require(row[1:]==[b'8'])
        elif name=='vdeg':require(row[1:]==[b'0'])
        elif name=='inner':
            from window import I
            from gram import sites
            require(sorted(sites(row[1]))==I)
        elif name=='claim':require(R(int(row[1]),int(row[2]))==R(3,40000))
        elif name=='ctab':
            _,n,v,h=map(int,[b'0',*row[1:]])
            p=list(map(int,next(rows)))
            require(len(p)==1024)
            kernel[n,v]=[R(x,1<<h)for x in p]
        elif name=='P':
            k=tuple(map(int,row[1].split(b',')))
            orb={tuple(x*y for x,y in zip(p,s))for p in permutations(k)for s in product((-1,1),repeat=3)}
            data['P']+=len(orb)*abs(int(row[2]))
        elif name=='T':data['T']+=2*abs(int(row[1]))
        elif name in ('H','E'):
            z=0
            for a in row[2 if name=='H'else 1:]:
                t,v=a.rsplit(b':',1)
                z+=abs(int(v))
                if name=='E':require(sum(p.split(b',')[0]==b'0'for p in t.split(b'/'))<=3)
            data[name]+=z*z
        elif name=='R':data['R']+=abs(int(row[3]))
        elif name=='plane':
            plane=row[1].decode()
            inner=row[2].split(b'/')
            length=1<<len(row[3].split(b'/'))
            pts={tuple(map(int,u.split(b',')))for u in inner}
            internal=sum(sum(abs(a-b)for a,b in zip(x,y))==1 for x in pts for y in pts if x<y)
            shape[plane]=(len(pts),6*len(pts)-internal)
        elif name=='B':
            for i in range(length):
                v=next(rows)
                require(len(v)==int(row[-1]))
                blocks[plane]=max(blocks[plane],sum(int(t)**2 for t in v))
        else:require(name=='F')
    require([counts[k]for k in ('P','T','H','R','E','B')]==[16,27910,1209,2324,157,283])
    require(all(counts[k]==1 for k in ('longcert','r','flin','fg','fe','ff','fh','fb','vdeg','inner','claim','def')))
    require(counts['ctab']==len(kernel)==3 and counts['plane']==len(shape)==3)
    for j,k in [('P','flin'),('T','flin'),('R','fg')]:data[j]=R(data[j],f[k])
    for j,k in [('H','fh'),('E','fe')]:data[j]=R(data[j],f[k]**2)
    for plane,(v,d)in shape.items():data[plane]=R(blocks[plane],f['fb']**2*2**v)/r0**(d//2)
    return data,kernel
if __name__=='__main__':
    c,k=norms()
    print({v:float(z)for v,z in c.items()})
    print({str(v):float(max(map(abs,z)))for v,z in k.items()})
