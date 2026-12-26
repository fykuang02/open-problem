"""Local cubic condition by reduction to linearly independent transitions."""
from collections import defaultdict, Counter
from functools import lru_cache
from itertools import product

names = 'a b c d e x y z w t u r s v A B C D E'.split()
# diagonal, one-flip, nearest hop, distance-two hop, pair, split ; odd q
tr = str.maketrans('+-','-+')
def basis():
    h = defaultdict(Counter)
    q = defaultdict(Counter)
    def add(dst,k,word):
        # sum over adjoint and reflection, then retain common sign once
        table={}
        for i,j in product(range(2),repeat=2):
            m=word if not i else word.translate(tr)
            m=m if not j else m[::-1]
            f=(-1)**(i+j) if dst is q else 1
            assert m not in table or f==table[m]
            table[m]=f
        for m,f in table.items():
            dst[m][(k,)]+=f
    for k,m in zip(names,['..n..','.n.n.','n..n.','n...n','n.n.n',
                          '.p+p.','np+p.','n.p+p','np+pn','p+-p.','np+-p','p+p-p','p+p+p','p+-+p']):
        add(h,k,m)
    for k,m in zip(names[14:],['np+p.','n.p+p','p+-p.','np+-p','p+p-p']):
        add(q,k,m)
    return h,q

def prod1(l,r):
    if l=='.':return r
    if r=='.':return l
    a,b={'n':(1,1),'p':(0,0),'+':(1,0),'-':(0,1)}[l]
    c,d={'n':(1,1),'p':(0,0),'+':(1,0),'-':(0,1)}[r]
    if b!=c:return '?'
    return [['p','-'],['+','n']][a][d]

@lru_cache(None)
def reduce_word(m):
    if '?' in m:return ()
    # p next to a changed site is forced on the unmodified neighbor
    for i,c in enumerate(m):
        if c in '+-n' and i+1<len(m) and m[i+1] in '+-n' and c+m[i+1] not in ('+-','-+'):
            return ()
    for i,c in enumerate(m):
        if c=='p' and not ((i and m[i-1] in '+-') or (i+1<len(m) and m[i+1] in '+-')):
            x=reduce_word(m[:i]+'.'+m[i+1:])
            y=reduce_word(m[:i]+'n'+m[i+1:])
            return x+tuple((a,-s) for a,s in y)
    return ((m.strip('.'),1),)

@lru_cache(None)
def comm(L,R,j):
    l=L.rjust(len(L)+max(-j,0),'.')
    r=R.rjust(len(R)+max(j,0),'.')
    n=max(len(l),len(r))
    l,r=l.ljust(n,'.'),r.ljust(n,'.')
    return tuple((m,t*s) for a,b,t in ((l,r,1),(r,l,-1))
        for m,s in reduce_word(''.join(prod1(x,y) for x,y in zip(a,b))))

def bracket(left,right,positive):
    out=defaultdict(Counter)
    for m,p in left.items():
        for n,q in right.items():
            coeff=None
            for j in range(1 if positive else 1-len(n),len(m)):
                for word,t in comm(m,n,j):
                    if coeff is None:
                        coeff=[(tuple(sorted(x+y)),a*b) for x,a in p.items() for y,b in q.items()]
                    for mon,c in coeff:out[word][mon]+=c*t
    return {l:{k:v for k,v in p.items() if v} for l,p in out.items() if any(p.values())}

def cubic():
    h,q=basis()
    f=bracket(h,h,True)
    for m,p in q.items():f.setdefault(m.strip('.'),{}).update(p)
    g=bracket(h,f,False)
    return f,g

import math
def reduce_polys(ps,order):
    columns=sorted({k for p in ps for k in p if p[k]},key=order)
    ix={m:i for i,m in enumerate(columns)}
    piv={}
    for p in sorted(ps,key=len):
        p={ix[k]:c for k,c in p.items() if c}
        while p:
            m=min(p)
            if m not in piv:
                gcd=math.gcd(*p.values()) * (1 if p[m]>0 else -1)
                piv[m]={x:c//gcd for x,c in p.items()}
                break
            q=piv[m]
            a,b=p[m],q[m]
            gcd=math.gcd(a,b)
            a,b=a//gcd,b//gcd
            if b!=1:p={x:c*b for x,c in p.items()}
            for x,c in q.items():
                z=p.get(x,0)-c*a
                if z:p[x]=z
                elif x in p:del p[x]
    return [{columns[x]:c for x,c in piv[i].items()} for i in sorted(piv)]
def mul(ps,idx):
    return [{tuple(sorted(m+(i,))):c for m,c in p.items()} for i in idx for p in ps]
def sub(ps,rep):
    out=[]
    for p in ps:
        r=Counter()
        for m,c in p.items():
            v=[]
            for x in m:
                y=rep.get(x,x)
                if type(y)==str:v.append(y)
                else:c*=y
            r[tuple(sorted(v))]+=c
        if any(r.values()):out.append({m:v for m,v in r.items() if v})
    return out

import sympy as sp
a,b,c,d,e,x,y,z,w,t,u,r,s,v,A,B,C,D,E=sp.symbols(' '.join(names))
sig=dict(zip(names,[a,b,c,d,e,x,y,z,w,t,u,r,s,v,A,B,C,D,E]))
def polynomial(p):
    return sum(c0*sp.prod(sig[j] for j in m) for m,c0 in p.items())

def degree(k):return len(k)+sum(x.isupper() for x in k)
def order(k):return (-degree(k),len(k),sorted("ABCDEabctxydewzursv".index(x) for x in k))
def xl(gs,rep,N):
    p=sub(gs,rep)
    for j in range(N+1):
        if j:
            small=[f for f in p if max(degree(k) for k in f)<4]
            p+=mul(small,[i for i in names[:14] if i not in rep])+mul(
                [f for f in small if max(degree(k) for k in f)<=2],names[14:])
        p=reduce_polys(p,order)
    return p

def alias(g,i,j):
    out=[]
    for p in g:
        z0=Counter()
        for k,c0 in p.items():
            z0[tuple(sorted(j if l==i else l for l in k))]+=(-1)**k.count(i)*c0
        out.append({m:v0 for m,v0 in z0.items() if v0})
    return out

def span(ps,polys):
    # Equal row ranks certify membership in the Q-span.
    def row(f):
        return {tuple(sorted(str(i) for i,m in zip(sig.values(),k) for _ in range(m))):int(t0)
                for k,t0 in sp.Poly(f,*sig.values()).terms()}
    assert len(reduce_polys(ps+[row(f) for f in polys],order))==len(ps)

def gb(rep,want):
    polys=reduce_polys(sub(original,rep),order)
    active={k for p in polys for m in p for k in m}
    gbasis=sp.groebner([polynomial(p) for p in polys],
        *[sig[i] for i in 'ABCDEedcbausrtwxyzv' if i in active],order='lex',domain=sp.QQ)
    for f in want:
        assert gbasis.reduce(sp.sympify(f))[1]==0,(rep,f)
    print('lex',','.join(k+'='+str(h) for k,h in rep.items()),len(gbasis),'generators',len(want),'checks',flush=True)

def necessity():
    # First eliminate z, without assuming a generic nonzero leading coupling.
    p2={('r','t'):2,('s','t'):-2,('s','u'):-1,('v','v'):-1,('z','z'):1}
    reduced=reduce_polys(original,order)
    span(reduced,[(r-s)*polynomial(p2)])
    print('local conditions',len(original),'rank',len(reduced),'factor confirmed',flush=True)
    for args,gs in [(dict(z=1,r="s"),original),(dict(z=1),original+[p2]+mul([p2],names[:14]))]:
        test=xl(gs,args,2)
        assert {():1} in test
        print('z=1,','r=s' if 'r' in args else 'second factor zero',len(test),'gives 1',flush=True)

    p=xl(original,dict(u=1,v=0),1)
    span(p,[x,y,w,z])
    gb(dict(u=1,v=0,x=0,y=0,w=0,z=0),[2*t+1,e,d,c,s,r])

    p=xl(original,dict(u=1,z=0),1)
    span(p,[v*(r+s)])
    p=xl(alias(original,'r','s'),dict(u=1,z=0),1)
    span(p,[v*(s+1),e*v,d])
    gb(dict(u=1,z=0,r=1,s=-1,d=0,e=0),
       [2*c-1,b+v*x-2*x*y-3,a+v*v+2*x*y+3,4*t-v*v+1,w+2*y-v,-v*v+2*v*y+1])

    p=xl(original,dict(u=0,r=1),1)
    span(p,[z,v,w])
    gb(dict(u=0,r=1,v=0,z=0,w=0),[x,t,s,d,e,b-2*c-2*y*y,y*(b-2*y*y),y*(a+2*y*y+2)])
    base=dict(u=0,r=0,z=0)
    gb(dict(base,v=1),[e+2*t*y,d-4*t*y+2*t,c,b+2*t*y,a-2*t*y-4*t,s-2*t*y,
                       4*t*t+y+1,w+y-1,x+y+1,y*y+y-1])
    gb(dict(base,v=0,s=1),[1])
    base.update(v=0,s=0)
    R=x*y+y*y-4
    gb(dict(base,t=1),[d,w,(x-y)*R,y*R,c*x-2*y,2*b*x+4*x+y**3-20*y,
                       2*a*x+x**3+16*y,16*e-2*a*y*y-32*c-4*x*y-y**4+20*y*y])
    gb(dict(base,t=1,x=0,y=0),[c*c,e-2*c])
    base.update(t=0)
    gb(dict(base,y=1),[x*(2*x+1)**2,w-8*x*x-4*x+2])
    gb(dict(base,x=0,y=1,w=-2),[e,a+b+2*c,a+b+d])
    G=a*b+b*b-1
    gb(dict(base,x=-1,y=2,w=-4),[e,d,a*a*b-a-b**3+b+4*c,a*G,G*(a*a-a*b+b*b-1)])
    gb(dict(base,x=1,y=0),[w,d,e])
    gb(dict(base,x=0,y=0,w=1),[1])

def verify(name,hvals,correction,relations=()):
    args=dict(zip(names,hvals+correction))
    ring=sp.groebner(relations,t,y,order='lex',domain=sp.QQ) if relations else None
    def reduce(p):
        f=sum(fac*sp.prod(args[x0] for x0 in k) for k,fac in p.items())
        if ring:return ring.reduce(sp.sympify(f))[1]
        return sp.cancel(f)
    for p in original:
        assert reduce(p)==0,(name,p)
    charge={m:reduce(p) for m,p in third.items() if reduce(p)!=0}
    print('substitution',name,len(charge),'third-charge words',max(map(len,charge),default=0),'range',flush=True)
    if name=='split':
        assert charge['n.np+p+p']==y
    if name=='bare flip':assert not charge

def families():
    verify('diagonal',[a,b,c,d,e]+[0]*9,[0]*5)
    verify('bare flip',[a,b,c,0,0,1,0,0,0]+[0]*5,[-b,-2*c,-1,0,0])
    verify('dressed golden',[1/b-b,b,0,0,0,-1,2,0,-4]+[0]*5,[0]*5)
    verify('xor',[a,b,-(a+b)/2,-a-b,0,0,1,0,-2]+[0]*5,[-b,0,0,0,0])
    verify('hop',[a,b,0,0,0]+[0]*4+[1,0,0,0,0],[0,0,-2*a-2*b,0,1])
    xx=4/y-y
    aa=-xx**2/2-8*y/xx
    bb=-2+(20*y-y**3)/(2*xx)
    cc=2*y/xx
    verify('double',[aa,bb,cc,0,0,xx,y,0,0,1,0,0,0,0],[-2*bb/y,-y,4*cc,-cc,1])
    verify('split',[2*t*y+4*t,-2*t*y,0,4*t*y-2*t,-2*t*y,-1-y,y,0,1-y,t,0,0,2*t*y,1],
           [-3*t*y,-t*y,y,0,t**2],[4*t*t+y+1,y*y+y-1])
    verify('distance two',[a,b,b/2,0,0]+[0]*6+[1,0,0],[0,0,0,0,-2*a-b])
    verify('assisted',[-2*y*y-2,2*y*y,0,0,0,0,y,0,0,0,0,1,0,0],[2*y**3+2*y,0,0,0,0])
    verify('blocked hop',[a,b,0,0,0]+[0]*4+[-sp.Rational(1,2),1,0,0,0],
           [0,0,a+b,-a-b,sp.Rational(1,4)])
    yy=(v-1/v)/2
    verify('mixed',[-v*v-2*x*yy-3,3-x/v,sp.Rational(1,2),0,0,x,yy,0,1/v,(v*v-1)/4,1,1,-1,v],
           [(v**3+v*v*x-5*v-9*x)/4,-(v**3+15*v+8*x+6*yy)/8,0,(7-3*v*v)/8,(v**4+30*v*v+32*x*yy+49)/16])

if __name__=='__main__':
    third,conditions=cubic()
    original=list(conditions.values())
    families()
    necessity()

def direct():
    # Independent dense 11-site calculation of the local expression in the question.
    import numpy as np
    L=11
    words=[''.join(z0) for z0 in product('01',repeat=L) if '11' not in ''.join(z0+(z0[0],))]
    ix={word:i for i,word in enumerate(words)}
    shift=np.array([ix[x0[1:]+x0[:1]] for x0 in words])
    def translate(M):return M[np.ix_(shift,shift)]
    def mat(polys,params):
        M=np.zeros((len(ix),len(ix)))
        for m,cfs in polys.items():
            cf=sum(val*math.prod(params[key] for key in mon) for mon,val in cfs.items())
            for word,j in ix.items():
                out=list(word)
                for k,ch in enumerate(m):
                    if ch=='.':continue
                    if word[k]!=('1' if ch in '-n' else '0'):break
                    out[k]='1' if ch in '+n' else '0'
                else:
                    M[ix[''.join(out)],j]+=cf
        return M
    def total(M):
        z0=M.copy()
        for j in range(1,L):
            M=translate(M)
            z0+=M
        return z0
    def residual(params):
        hh,qq=basis()
        h0=mat(hh,params)
        q0=mat({m.strip('.'):p for m,p in qq.items()},params)
        h1=h0.copy()
        for j in range(4):
            h1=translate(h1)
            q0+=h0@h1-h1@h0
        H,T=total(h0),total(q0)
        return np.linalg.norm(H@T-T@H),np.linalg.norm(T)
    yy=-(1+math.sqrt(5))/2
    tt=math.sqrt(-yy-1)/2
    params=dict(zip(names,[2*tt*yy+4*tt,-2*tt*yy,0,4*tt*yy-2*tt,-2*tt*yy,
               -1-yy,yy,0,1-yy,tt,0,0,2*tt*yy,1,-3*tt*yy,-tt*yy,yy,0,tt**2]))
    err,norm=residual(params)
    assert err<1.e-9 and norm>1
    err2,_=residual(params|{'z':0.01})
    assert err2>1.e-3
    print('11-site independent split check',len(words),'states, error < 1e-9, charge norm',round(norm,6),
          'detuned error',round(err2,6))

if __name__=="__main__":direct()

# Alternative support convention. Enumerate projected unguarded corrections.
def extra_basis():
    Q={}
    for length in range(1,6):
        for letters in product('.+-n',repeat=length):
            if letters[0]=='.' or letters[-1]=='.' or not set(letters).intersection('+-'):
                continue
            word='.'+''.join(letters)+'.'
            if any(word[i:i+2] in ('++','--','+n','-n','nn','n+','n-') for i in range(len(word)-1)):
                continue
            # Before multiplication insert empty-site guards, including external ones.
            word=''.join('p' if b=='.' and ((i and word[i-1] in '+-') or
                         (i+1<len(word) and word[i+1] in '+-')) else b
                         for i,b in enumerate(word)).strip('.')
            if word in Q or word==word[::-1]:continue
            symm=[word,word[::-1],word.translate(tr),word.translate(tr)[::-1]]
            for m,sign in zip(symm,[1,-1,-1,1]):
                Q[m]={(word,):sign}
    return Q

def extended():
    Q=extra_basis()
    h,_=basis()
    K=bracket(h,Q,False)
    words=sorted({k[0] for p in Q.values() for k in p})
    assert Counter(map(len,words))=={4:2,5:3,6:10,7:8}
    print('projected correction dimensions 5+10+8',flush=True)
    G='dersuvwz'
    six=[m for m in words if len(m)==6]
    seven=[m for m in words if len(m)==7]
    assert six[0]=='p+-+-p' and [six[j] for j in [4,6,7,8]]==['p+p+pn','p+p-pn','p+p..n','p+pn.n']
    uni=lambda m:(len(m),m)
    def consequence(ps,extra):
        assert len(reduce_polys(ps+extra,uni))==len(reduce_polys(ps,uni))
    def top(L,R,rep):
        # Check that all other terms actually vanish at these lengths.
        assert not sub([p for m,p in conditions.items() if len(m)>=L],rep)
        other=[{mon:val for mon,val in p.items() if max(map(len,mon))<R}
               for m,p in K.items() if len(m)>=L]
        assert not sub(other,rep)
        rows=[{mon:val for mon,val in p.items() if max(map(len,mon))==R}
              for m,p in K.items() if len(m)==L]
        return reduce_polys(sub(rows,rep),uni)
    def zero(ms):
        return [{(m,):1} for m in ms]
    # Width seven, then six. Charts are homogeneous in the Hamiltonian.
    for var in G:
        consequence(top(10,7,{var:1}),zero(seven))
    for var in 'zrsu':
        ps=top(9,6,{var:1})
        consequence(ps+mul(ps,[j for j in G if j!=var]),zero(six))
    print('leading tests passed for all eight genuine range-five coordinates and z,r,s,u',flush=True)
    base=dict(z=0,r=0,s=0,u=0)
    varF=sp.Symbol('F')
    def wide_gb(rep,mapping,claims):
        ps=defaultdict(Counter)
        for m,p in conditions.items():ps[m].update(p)
        for m,p in K.items():
            for mon,coeff in p.items():
                key,word=sorted(mon,key=len)
                if word in mapping:
                    ps[m][tuple(sorted((key,)+tuple(mapping[word])))]+=coeff
        red=reduce_polys(sub(ps.values(),rep),uni)
        vars_here={key for p in red for mon in p for key in mon}
        symbols=sig|{'F':varF}
        eqs=[sum(cf*sp.prod(symbols[j] for j in mon) for mon,cf in p.items()) for p in red]
        basis0=sp.groebner(eqs,*[symbols[j] for j in 'ABCDEFedcbausrtwxyzv' if j in vars_here],
                          order='lex',domain=sp.QQ)
        for poly in claims:
            assert basis0.reduce(sp.sympify(poly))[1]==0
        print('wide lex',','.join(j+'='+str(rep[j]) for j in rep),len(basis0),'generators',flush=True)
    ps=top(9,6,base|dict(v=1))
    consequence(ps,zero(six[1:])+[{tuple(sorted((j,six[0]))):1} for j in 'dew'])
    wide_gb(base|dict(v=1,d=0,e=0,w=0),{six[0]:'F'},[1])
    base.update(v=0)
    mapping={six[4]:'Fw',six[6]:'Fw',six[7]:'Fd',six[8]:'Fe'}
    for more,slot,claims in [(dict(w=1),4,[varF]),(dict(w=0,d=1),7,[y*y,t*t]),
                             (dict(w=0,d=0,e=1),8,[y*y,t*t])]:
        rep=base|more
        ps=top(9,6,rep)
        target=zero([m for m in six if m not in mapping])
        for m,pair in mapping.items():
            diff=Counter({(m,):1})
            diff[tuple(sorted((six[slot],pair[1])))]-=1
            target+=sub([diff],rep)
        consequence(ps,target)
        wide_gb(rep,mapping,claims)
    low={j:0 for j in G}
    low['y']=1
    consequence(top(9,7,low),zero(seven))
    ps=top(8,6,low)
    consequence(ps+mul(ps,'ct'),zero(six))
    # On the two vacuous families the boost alone has projected support
    # realizable by a correction before supplying its exterior guards.
    boost=bracket(h,h,True)
    for allowed in ('abcdex','abcxt'):
        rep={j:0 for j in names[:14] if j not in allowed}
        support=[m for m,p in boost.items() if sub([p],rep)]
        assert all(len(m.strip('p'))<=5 and m in Q for m in support)
        print('zero-charge family',allowed,len(support),'oriented words')

if __name__=='__main__':extended()
