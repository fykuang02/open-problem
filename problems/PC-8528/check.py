def transfer(K=16,H=14):
 # b=0 equal turn, each b length j encodes j+1 turns and j+2 edges
 def loop(word):
    x,y=1,0;t=1;a=0
    for r in [0]+list(word):
        if r:t=-t
        a=(a+t)%6
        u,v=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))[a]
        x+=u;y+=v
    return (x,y)==(0,0)
 words=[''];bad=set();prefix={''}
 for i in range(H):
    words=[a+str(t) for a in words for t in (0,1) if not any((a+str(t)).endswith(e)for e in bad)]
    if i%2:
        for b in words:
            if loop(list(map(int,b))):bad.add(b);prefix.update(b[:i] for i in range(len(b)))
 states=[(1,1,'')];idx={states[0]:0};mat=[]
 for a,b,w in states:
    row=[]
    for t in '01':
        u=w+t
        if any(u.endswith(e) for e in bad):continue
        while u not in prefix:u=u[1:]
        s=(b,(a+1 if a<K+1 else K) if t=='1' else 1,u)
        if s not in idx:idx[s]=len(states);states.append(s)
        row.append((idx[s],a if t=='1' else 0))
    mat.append(row)
 return mat,bad

from fractions import Fraction as Q
D=10**9
def upper(q,deg):
    a,b=0,D
    def ok(x):return x**deg*q.denominator>=D**deg*q.numerator
    while not ok(b): b*=2
    while b>a+1:
        c=(a+b)//2
        if ok(c):b=c
        else:a=c
    return b
def test(n,x,r,s,mat,K=16):
    x=Q(x)
    mu=Q(184776,100000)
    assert mu**2>2 and (mu**2-2)**2>2
    z=[1,1+n*x**6]
    for _ in range(K-1):z.append((1+x**4)*z[-1]+(n*x**6-x**4)*z[-2])
    for _ in range(2):z.append(n*x**6*z[-2])
    w=[upper((x**6*z[i]/z[i+1])**s *mu**(6*(s-r)),6*r)for i in range(K+2)]
    v=[10**12]*len(mat)
    for j in range(1,501):
        vv=[sum(v[q]*w[k] for q,k in row) for row in mat]
        if all(y<D*x for x,y in zip(v,vv)):
            assert min(v)>0
            print(n,x,Q(r,s),'PASS',j)
            return
        v=[max(1,(y+D-1)//D) for y in vv]
    raise AssertionError((n,x))
if __name__=='__main__':
    mat,bad=transfer()
    print(len(bad),'forbidden words,',len(mat),'states')
    for row in [(50,'.65',1,4),(80,'.707107',1,3),(143,'.8',1,2),(350,1,4,5),(1510,'1.5',1,1),(2250,'5/3',1,1),(4300,2,1,1),(20500,3,1,1),(170000,5,1,1)]:
        test(*row,mat)
