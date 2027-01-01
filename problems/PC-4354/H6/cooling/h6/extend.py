"""Check lower-temperature certificates in exact arithmetic, using the pinned #9451 operator maps."""
from rebuild import *
from star_verify import upper_star
from fractions import Fraction as F
import math,time
import scipy.sparse as sp
t,u=F(245,1000),F(319,1000)
S=1<<34
D=1000<<43
ONE=S*S*D
assert cf.SH==34
def up(v):return math.ceil(D*v)
def contracts(o,table,Y):
    # Identical arithmetic to cf.contract with projection to the affected coordinates.
    assert Y.dtype==object
    I,J,K,V=table
    if len(V)==0:return
    a,b=int(K.min()),int(K.max())+1
    if b-a<20000 or len(V)>150000:
        o[a:b]+=cf.contract([I,J,K-a,V],Y,b-a)
    else:
        ix,inv=np.unique(K,return_inverse=True)
        o[ix]+=cf.contract([I,J,inv,V],Y,len(ix))
def factors(z,BL,B,E,T):
    # Scale the G,R terms independent of mu by D and round each coefficient upward.
    out={}
    for (_,x4,s),R in zip(B,E):
        b=_
        e=BL[b]
        x=F(x4,4)
        ex=cf.exp_up(x)
        Y=cf.gram(R[:,0])
        if R.shape[1]==1:
            G=Y*up(-T*(1+x-cf.ETA)); H=Y*up(T*ex)
        else:
            assert R.shape[1]==8
            G=Y*up(-T*(x-cf.ETA+cf.W0)); H=Y*up(T*cf.W0*ex)
            for j,(w,q) in enumerate(zip(cf.W_,cf.S_)):
                Z=cf.gram(R[:,1+j])
                G+=cf.gram(R[:,0]-R[:,1+j])*up(T*w/q)+Z*up(-T*w)
                H+=Z*up(T*w*ex)
        if (b,s) not in out:out[b,s]=[Y,G,H]
        else:
            a=out[b,s]; a[0]+=Y; a[1]+=G; a[2]+=H
    return out
def slope(BL,fg,r=0,n=.35,d=.022,detail=False):
    # Find additional positive squares for the slope. No spectral assumption about the trial weights.
    # A shift mu_s(T) = mu_s(t) + r (t-T) adds r * ch * Y to the sensitivity.
    y=np.zeros(len(cf.mons))
    for i,(P,Q) in enumerate(cf.mons):
        if P==Q:
            ns=len({a//2 for a in P})
            y[i]=(-1)**(len(P)*(len(P)-1)//2)*n**(2*ns-len(P))*d**(len(P)-ns)
    l=(len(BL)-40)//2; assert l in (3,5)
    out=np.zeros(len(y),object)
    H0=int(t*ONE)
    assert H0==t*ONE and H0%2**56==0
    for b in range(40,40+l):
        dim=BL[b]['n'];assert BL[b+l]['n']==dim
        for s in (0,1):
            G,H=[np.zeros((dim,dim),object) for _ in range(2)]
            if (b,s) not in fg and (b+l,s) not in fg:continue
            for j in (b,b+l):
                if (j,s) not in fg:continue
                Y,P,Q=fg[j,s]
                shift=r*t*D*BL[j]['ch']
                assert int(shift)==shift
                X=Y*int(shift)-P
                Z=-Q
                # Try the adjoint pairing with the same group coordinates. Only the heuristic uses it.
                if j==b:G+=X;H+=Z
                else:G+=Z;H+=X
                contracts(out,cf.part(BL[j],'G',s),X)
                contracts(out,cf.part(BL[j],'R',s),Z)
            W=np.zeros((dim,dim))
            for k in ('G','R'):
                I,J,K,V=cf.part(BL[b],k,s)
                np.add.at(W,(I,J),V*y[K])
            w,U=np.linalg.eigh((W+W.T)/2)
            w=w.clip(min=1e-6)
            M=(U*np.sqrt(w))@U.T; N=(U/np.sqrt(w))@U.T
            A=M@((G-H).astype(float)/H0)@M
            z,V=np.linalg.eigh((A+A.T)/2)
            for k,h in [('G',-1),('R',1)]:
                R=np.rint((V*np.sqrt((h*z).clip(min=0))).T@N*2**28).astype(np.int64)
                assert int(np.max(abs(R.astype(object))))<2**42 and dim<=400
                contracts(out,cf.part(BL[b],k,s),cf.gram(R)*(H0//2**56))
    return (out,H0) if detail else upper_star(out,H0)
def projection(full):
    den=math.lcm(*(b.denominator for a in full for b in a.values()))
    I=[];J=[];V=[]
    for i,row in enumerate(full):
        for j,b in row.items():
            I.append(i);J.append(j);V.append(int(den*b))
    return np.array(I),np.array(J),np.array(V,dtype=object),den
def baseline(z,c,v,BL,ST,Q,proj,fg,diagnose=False):
    a,V=cf.start(z,Q);assert a==-176
    r=V*(D//cf.QC)
    for (b,s),(Y,G,H) in fg.items():
        mu=D*BL[b]['ch']*v[s]
        assert mu==int(mu)
        for k,X in [('C',Y*D),('G',G+Y*int(mu)),('R',H)]:
            contracts(r,cf.part(BL[b],k,s),-X)
    blocks=cf.ints(z,f'blocks{c}',2)
    assert blocks.shape[1]==2 and len(blocks)<=5000
    for q,(b,s) in enumerate(blocks.tolist()):
        assert 0<=b<len(BL) and s in ((0,1) if BL[b]['two'] else (0,))
        R=cf.vectors(z,f'R{c}_{q}',BL[b]);assert R.shape[1]==1
        contracts(r,cf.part(BL[b],'G',s),-cf.gram(R[:,0])*D)
    lam=cf.ints(z,f'lam{c}',1);assert len(lam)==len(ST)
    for l,op in zip(lam.tolist(),ST):
        for k,w in op.items():r[k]-=l*w*S*D
    I,J,V,den=proj
    o=np.zeros(len(r),object)
    np.add.at(o,J,r[I]*V)
    assert cf.ids[(),()]==0
    if diagnose:
        return o,den*ONE,r
    q=-o[0];o[0]=0
    bias=sum((o[i]*(-1)**(len(P)*(len(P)-1)//2) for i,(P,Q) in enumerate(cf.mons) if i and P==Q),0)
    tot=sum(map(abs,o.tolist()))
    amp=ONE*den
    return F((2*q-bias)*3+5*tot,6*amp),F(tot,amp)
def check(fn,BL,ST,Q,proj,high=True):
    z=np.load(fn,allow_pickle=False);assert cf.finite(z,'strip',2)==[t,u]
    B=cf.ints(z,'eblocks',2); assert B.shape[1]==3 and len(B)<=5000
    use=[set(),set()];B=B.tolist()
    for b,x4,s in B:
        assert 0<=b<len(BL) and BL[b]['kind']=='eeb' and s in (0,1)
        use[s].add(BL[b]['ch'])
    E=[cf.vectors(z,f'E{q}',BL[b]) for q,(b,_,_) in enumerate(B)]
    V=cf.ints(z,'vertices',2);assert V.shape[1]==2 and 1<=len(V)<=20
    V=[(F(x,1000),F(y,1000)) for x,y in V.tolist()]
    assert all(abs(x)<50 and abs(y)<50 for x,y in V)
    rays=cf.ints(z,'unbounded',1).tolist()
    assert len(set(rays))==len(rays) and all(0<=d<4 for d in rays)
    for d in rays:
        x,y=cf.DIRS[d];s=0 if x else 1
        assert use[s]<={-(x+y)}
    sym=sorted((b,x4,s,e.tobytes()) for (b,x4,s),e in zip(B,E))==sorted((b,x4,1-s,e.tobytes()) for (b,x4,s),e in zip(B,E))
    low=factors(z,BL,B,E,t)
    gamma,err=slope(BL,low)
    vals=[];highs=[]
    for i,v in enumerate(V):
        v0,tot=baseline(z,2*i,v,BL,ST,Q,proj,low)
        vals.append(v0)
        print(fn.stem,i,'base',cf.up(v0,10),'res',cf.up(tot,10),'slope',cf.up(gamma,8),'err',cf.up(err,10),'cut',cf.up((v0+t*gamma)/(16/cf.PI_HI+gamma),10),flush=True)
    if high:
        hi=factors(z,BL,B,E,u)
        highs=[baseline(z,2*i+1,v,BL,ST,Q,proj,hi)[0] for i,v in enumerate(V)]
        print(fn.stem,'high',*(cf.up(h,8) for h in highs),flush=True)
    return dict(file=fn.name,vertices=[[str(x),str(y)] for x,y in V],rays=rays,symmetric=sym,lower=list(map(str,vals)),slope=str(gamma),error=str(err),upper=list(map(str,highs)))
def run():
    cf.quadrature()
    docs=[]
    for d in ('c','d'):
        BL,ST,Q,full=load(d)
        proj=projection(full);del full
        for file in sorted((root/'upstream'/'cert'/d).glob('*.npz'),key=lambda f:(f.stem!='f_s4',f.stem)):
            if len(sys.argv)>1 and file.stem not in sys.argv: continue
            docs.append(check(file,BL,ST,Q,proj))
            if len(sys.argv)==1:
                (root/'bounds.json').write_text(json.dumps(docs,indent=2),encoding='utf8')
        del BL,ST,Q,proj
if __name__=='__main__':run()
