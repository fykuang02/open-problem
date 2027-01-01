"""Second arithmetic pass at the two critical vertices. Uses the same pinned CAR tables."""
from extend import *
from tail import compress
from cluster import estimate,option
from star import sites
from itertools import combinations
def check_signs(n=8):
    hits=0
    for k in range(n+1):
        for A in combinations(range(n),k):
            for B in combinations(range(n),k):
                p=sum(1<<i for i in A)
                q=sum(1<<i for i in B)
                mask=0
                for i in A+B:mask^=(1<<i)-1
                avail=((1<<n)-1)^(p|q)
                x=avail
                while True:
                    sgn=1;z=q|x
                    for i in reversed(B):
                        assert z&(1<<i)
                        if (z% (1<<i)).bit_count()%2:sgn=-sgn
                        z^=1<<i
                    for i in reversed(A):
                        assert not z&(1<<i)
                        if (z% (1<<i)).bit_count()%2:sgn=-sgn
                        z^=1<<i
                    assert z==(x|p)
                    assert sgn==(-1)**(k*(k-1)//2+(x&mask).bit_count())
                    hits+=1
                    if x==0:break
                    x=(x-1)&avail
    print(f'{hits} occupation transitions on {n} modes agree with explicit creation and annihilation')
def direct_accumulate(res,table,Y):
    # Python integers all the way, with sparse contributions chunked to limit memory.
    I,J,K,V=table
    for pos in range(0,len(I),100000):
        s=slice(pos,pos+100000)
        val=Y[I[s],J[s]]*V[s].astype(object)
        np.add.at(res,K[s],val)
def puregram(R):
    v=R.astype(object)
    return v.T@v
def check(name,BL,ST,Q,full,base,peak):
    z=np.load(root/'upstream'/'cert'/'c'/name,allow_pickle=False)
    mu=tuple(F(int(x),1000) for x in z['vertices'][0])
    a=F(int(z['a']),4096)
    res=np.zeros(len(cf.mons),object)
    for table,c in zip(Q,[-2,4*a,-2*a*a]):
        assert c*ONE==int(c*ONE)
        for i,v in table.items():res[i]+=int(c*ONE)*v
    jobs={}
    def append(table,Y,n):
        if id(table) in jobs:jobs[id(table)][1]+=Y
        else:jobs[id(table)]=[table,Y.copy()]
        return 0
    save=cf.QC,cf.contract,cf.gram
    cf.QC,cf.contract,cf.gram=D,append,puregram
    B=z['eblocks'].tolist()
    E=[]
    for j,(b,x4,s) in enumerate(B):
        E.append(z[f'E{j}'])
        cf.eeb(BL[b],s,E[j],F(x4,4),t,mu[s],len(cf.mons))
    cf.QC,cf.contract,cf.gram=save
    # Independent per-x construction versus grouping on each matrix before rounding.
    fg=factors(z,BL,B,E,t)
    for (b,s),(Y,G,H) in fg.items():
        for k,M in [('C',Y*D),('G',G+Y*int(D*BL[b]['ch']*mu[s])),('R',H)]:
            table=cf.part(BL[b],k,s)
            _,Y0=jobs.pop(id(table))
            assert np.array_equal(M,Y0)
            direct_accumulate(res,table,-Y0)
    assert not jobs
    print(name,'exact original per-row energy forms match',flush=True)
    for j,(b,s) in enumerate(z['blocks0'].tolist()):
        R=z[f'R0_{j}'][:,0]
        Y=puregram(R)
        assert np.array_equal(Y,cf.gram(R))
        direct_accumulate(res,cf.part(BL[b],'G',s),-Y*D)
    for l,op in zip(z['lam0'].tolist(),ST):
        for k,v in op.items():res[k]-=l*v*ONE//S
    print(name,'direct unbounded-integer Gram products and contractions done',flush=True)
    red=defaultdict(F)
    for i,x in enumerate(res.tolist()):
        if x:
            for k,b in full[i].items():red[k]+=x*b
    den=math.lcm(*(v.denominator for v in red.values()))
    o=np.zeros(len(res),object)
    for i,x in red.items():o[i]=int(x*den)
    one=den*ONE
    center=sum((v*(-1)**(len(cf.mons[i][0])*(len(cf.mons[i][0])-1)//2) for i,v in red.items()
                if i and cf.mons[i][0]==cf.mons[i][1]),F())
    low=(-red[0]-center/2+F(5,6)*sum(abs(v) for i,v in red.items() if i))/ONE
    assert low==F(base['lower'][0])
    assert -F(o[0],one)==F(peak['vacuum_base'])
    precise=compress(o,one)
    assert abs(precise-F(peak['base']))<F(1,10**10)
    print(name,'projected residual matches, grouped cost <=',cf.up(precise,12),flush=True)
    coeff,d0=slope(BL,fg,detail=True)
    keep=[];tail=0
    for i in np.flatnonzero(coeff):
        if option(cf.mons[i],sites):keep.append((cf.mons[i],int(coeff[i])))
        else:tail+=abs(int(coeff[i]))
    h,_=estimate(sites,keep,d0)
    h+=F(tail,d0)
    assert h<=F(base['slope'])+F(1,10**5)
    T0=F('0.24471')
    p=16*T0/(cf.PI_HI*(precise+(t-T0)*h))
    assert p>F('1.0000008')
    print(name,'alternative star slope <=',cf.up(h,10),'individual admissible lambda >=',cf.down(p,10),flush=True)
if __name__=='__main__':
    from collections import defaultdict
    check_signs()
    BL,ST,Q,full=load('c')
    peaks=json.loads((root/'peak.json').read_text())
    base={row['file']:row for row in json.loads((root/'bounds.json').read_text())}
    for name,row in peaks.items():check(name,BL,ST,Q,full,base[name],row)
    print('Two-corner arithmetic audit passed.')
