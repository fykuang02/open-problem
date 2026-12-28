"""Exact local elimination for the blockade chain. No third-party modules."""
from collections import defaultdict
from math import gcd
from itertools import product

D = (('a','b'), ('a.n','b.n','n.a','n.b'), ('aba','bab'))
bits = {'a': (0,1), 'b': (1,0), 'n': (1,1), '0': (0,0)}
name = {v:k for k,v in bits.items()}

def legal(w):
    return not any(x in bits and y in bits and any(a*b for a,b in zip(bits[x],bits[y]))
                   for x,y in zip(w,w[1:]))

def words(r):
    layer = list('abn')
    for l in range(1,r+1):
        yield from (w for w in layer if w[-1]!='.')
        layer = [w+v for w in layer for v in 'abn.' if legal(w[-1]+v)]

def guard(w,start=0):
    d = {start+i:bits[v] for i,v in enumerate(w) if v!='.'}
    for i in list(d):
        d.setdefault(i-1,bits['0'])
        d.setdefault(i+1,bits['0'])
    return d

def multiply(u,v):
    d = v.copy()
    for i,(a,b) in u.items():
        if i in d:
            if b != d[i][0]:
                return
            d[i] = (a,d[i][1])
        else:
            d[i] = (a,b)
    k = min(d)
    w = [name[d[i]] if i in d else '.' for i in range(k,max(d)+1)]
    if not legal(w):
        return
    forced = {j for i,c in enumerate(w) if c in 'abn' for j in (i-1,i+1)}
    zeros = [i for i,c in enumerate(w) if c=='0' and i not in forced]
    w = ['.' if c=='0' else c for c in w]
    for choices in product('.n', repeat=len(zeros)):
        for i,c in zip(zeros,choices):
            w[i] = c
        if legal(w):
            s = ''.join(w)
            yield s.strip('.'), k+len(s)-len(s.lstrip('.')), (-1)**choices.count('n')

def equations(r):
    rows = defaultdict(lambda:defaultdict(int))
    for w in words(r):
        u = guard(w)
        for i,group in enumerate(D):
            for h in group:
                for j in range(-len(h),len(w)+1):
                    v = guard(h,j)
                    for a,b,e in ((u,v,1),(v,u,-1)):
                        for out,x,t in multiply(a,b):
                            if out:
                                rows[out][(w,i,-x)] += e*t
    return [{c:t for c,t in row.items() if t} for row in rows.values()]

def combine(a,b,x,y):
    out = {k:t*x for k,t in a.items()}
    for k,t in b.items():
        out[k] = out.get(k,0)+t*y
    g = gcd(*out.values())
    return {k:v//g for k,v in out.items() if v}

def eliminate(rows):
    piv = {}
    for r in sorted(rows,key=len):
        while r:
            k = max(r)
            if k not in piv:
                piv[k] = r
                break
            r = combine(r,piv[k],piv[k][k],-r[k])
    for k in sorted(piv):
        row = piv[k]
        while 1:
            z = max((v for v in row if v!=k and v in piv),default=None)
            if z is None:
                break
            row = combine(row,piv[z],piv[z][z],-row[z])
        piv[k] = row
    return piv

def probe(rows,active,width):
    group = {w for i in active for w in D[i]}
    alive = set(words(8))
    counts = []
    while 1:
        rws = [{(z+j,w,i):v for (w,i,z),v in row.items() if w in alive and i in active}
               for row in rows for j in range(width)]
        dead = {w for (z,w,i),row in eliminate(rws).items() if len(row)==1}
        counts.append(len(alive))
        assert not dead & group
        if not dead:
            if width==4: break
            width=4
        alive -= dead
    assert alive == group | ({'n.n'} if active==(0,1) else set())
    print("support",active,"word counts",*counts)
    m = 6
    rws = [{(z+j,w,i):v for (w,i,z),v in row.items() if w in alive and i in active}
               for row in rows for j in range(-m,m+1)]
    piv = eliminate(rws)
    def holds(a,b):
        r = {a:1,b:-1}
        while r:
            k = max(r)
            if k not in piv: return False
            r = combine(r,piv[k],piv[k][k],-r[k])
        return True
    tests = [((0,'a',0),(1,'a',0))]
    tests += [((0,w,0),(0,'a',i)) for i in active for w in D[i] if w!='a']
    for _ in range(4):
        more=[]
        for i in active:
            def key(k):
                j,w,h=k
                return (h!=i or j not in range(-2,3),k)
            p = eliminate([{key(k):v for k,v in row.items()} for row in rws])
            for (bad,k),row in p.items():
                if bad: continue
                assert all(not tag and h==i for tag,(j,w,h) in row)
                for l in active:
                    for z in range(-m+2,m-1):
                        more.append({(j+z,w,l):v for (_, (j,w,h)),v in row.items()})
        prev = len(piv)
        rws += more
        piv = eliminate(rws)

        if len(piv)==prev: break
    assert all(holds(a,b) for a,b in tests)
    print("final rank",len(piv),"verified coefficient equalities",len(tests))

def direct_test():
    # Evaluate nested brackets and the exceptional diagonal charges on a ring.
    N = 12
    def ok(s):
        return not any(s[j]*s[j-1] for j in range(N))
    def flip(s,j):
        t=list(s)
        t[j]=1-s[j]
        return tuple(t)
    def action(s,part):
        for j in range(part,N,2):
            if not s[j-1] and not s[(j+1)%N]:
                yield flip(s,j)
    def diag(s,r):
        return sum((-1)**((j-r)//2)*s[j]*s[(j+2)%N] for j in range(r,N,2))
    count=0
    for s in product([0,1],repeat=N):
        if not ok(s): continue
        count+=1
        terms=defaultdict(int)
        for a,b in ((0,1),(1,0)):
            for c in (0,1):
                for (i,j,k),sg in (((b,a,c),1),((c,b,a),-1)):
                    for x in action(s,i):
                        for y in action(x,j):
                            for t in action(y,k):
                                terms[t]+=sg*(1-2*a)*(2*c-1)
        for j in range(N):
            if not s[j-1] and not s[(j+1)%N]:
                d = s[j-2]+s[(j+2)%N]
                y = flip(s,j)
                terms[y]-=d-2
                if d!=1:
                    assert all(diag(s,r)==diag(y,r) for r in (0,1))
            if (s[j-1],s[j],s[(j+1)%N]) in ((0,1,0),(1,0,1)):
                y=flip(flip(flip(s,j-1),j),(j+1)%N)
                if ok(y):
                    terms[y]+=2
        assert not any(terms.values())
    print("direct bracket and period-four checks on",count,"configurations")

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    direct_test()
    eq = equations(8)
    print('input words',len(list(words(8))),'output labels before cancellation',len(eq))
    for act in [(0,1,2),(0,1),(0,2),(0,)]: probe(eq,act,1)
