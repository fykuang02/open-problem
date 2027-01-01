"""Metadata, sectors and independent Fock-space tests for the common-field shift."""
from thermal import *
from hashlib import sha1,sha256
from collections import Counter
def verify_rows(T):
    # Compute each term from the operator product in the full 3-site space.
    fields=F('3.152'),-F('.848')
    H=[[F(0) for _ in range(64)] for i in range(64)]
    def inject(word,coef):
        for i,j,v in transition(word):
            H[i][j]+=v*coef/2
            H[j][i]+=v*coef/2
    cd=lambda i:((0,i),)
    c=lambda i:((1,i),)
    n=lambda i:cd(i)+c(i)
    for x in range(3):
        D=n(2*x)+n(2*x+1)
        for s,mu in enumerate(fields):
            X=n(2*x+(1-s))+c(2*x+s)
            Y=tuple((1-a,o) for a,o in X[::-1])
            inject(Y+D+X,F(8,3))
            inject(Y+X+D,-F(8,3))
            inject(Y+X,mu/3)
            inject(X+Y,T*F('.368')/3)
            for j in range(3):
                if abs(j-x)!=1:continue
                for r in [0,1]:
                    for a,b in ((x,j),(j,x)):
                        K=cd(2*a+r)+c(2*b+r)
                        inject(Y+K+X,F(-1))
                        inject(Y+X+K,F(1))
    demand(H==thermal(sum(fields),T,F(1),-1,F('.368')))
def verify_metadata():
    pin=json.loads((repo/'tree.json').read_bytes())
    demand(pin['sha']=='a9416299d5095362c8142459847914a8b165cf0d' and not pin['truncated'])
    hashes={x['path']:x['sha'] for x in pin['tree']}
    def source(folder):
        b=(repo/'upstream'/folder).read_bytes()
        demand(sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==hashes[folder])
        return b
    for name in ('check_field.py','check_dressed.py','angular.py'):
        source(name)
    records={r['file']:r for r in json.loads((repo/'bounds.json').read_bytes())}
    total_points=total_files=total_rows=0
    for folder in ['cert/c/','cert/d/']:
        B=json.loads(source(folder+'ops.json'))['blocks']
        charges={}
        demand(len(B) in (46,50))
        for i,block in enumerate(B):
            demand((block['kind']=='eeb')==(i>=40))
            if i<40:continue
            Q={tuple(sum(2*k-1 for k,s,x,y in word if s==j) for j in (0,1)) for P in block['ops'] for v,word in P}
            demand(len(Q)==1 and next(iter(Q)) in [(1,0),(-1,0)])
            charges[i]=next(iter(Q))[0]
            H=dict(block['H'])
            demand(len(H)==len(block['H']) and H[0]==1)
            for g,(a,b,c,d) in enumerate(DS):
                if g not in H:continue
                demand(H[g] in (-1,1))
                for h in H:
                    e,f,l,k=DS[h]
                    w=DS.index((a*e+b*l,a*f+b*k,c*e+d*l,c*f+d*k))
                    demand(H[g]*H[h]==H[w])
        for name in hashes:
            if not (name.startswith(folder) and name.endswith('.npz')):continue
            source(name)
            rec=records[Path(name).name]
            total_files+=1
            with zipfile.ZipFile(repo/'upstream'/name) as z:
                shape,V=ints(z,'vertices')
                demand(len(shape)==2 and shape[1]==2 and [(F(a,1000),F(b,1000)) for a,b in zip(V[::2],V[1::2])]==[tuple(map(F,r)) for r in rec['vertices']])
                total_points+=len(V)//2
                demand(ints(z,'a')==((),(-176,)) and list(ints(z,'unbounded')[1])==rec['rays'])
                length,data_=ints(z,'eblocks')
                demand(length[1]==3)
                total_rows+=length[0]
                seen=Counter()
                for i,(o,x,s) in enumerate(zip(data_[::3],data_[1::3],data_[2::3])):
                    demand(o in charges and abs(x)<=48 and s in (0,1))
                    for ray in rec['rays']:
                        if s==ray//2:demand(charges[o]==1-2*(ray%2))
                    marker=sha256(z.read('E%d.npy'%i)).digest()
                    seen[o,x,s,marker]+=1
                if rec['symmetric']:
                    for key,v in seen.items():
                        o,x,s,w=key
                        demand(seen[o,x,1-s,w]==v)
    demand(total_files==len(records)==15 and total_points==24)
    print('Pinned c/d modules and metadata verified.',total_files,'cells,',total_points,'finite vertices,',total_rows,'field blocks.')
if __name__=='__main__':
    verify_metadata()
    for T in (F('.244707'),F('.245')):
        verify_rows(T)
        print('Direct products on all 64 configurations agree for the onsite thermal matrix at',T)
