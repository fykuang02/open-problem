"""Binary Clifford and crossing checks for the boundary example. No symbolic search certificate
is needed for the infinite gates. These finite samples verify identities used in the proof.
"""
from itertools import product
from random import Random
from math import log, exp, e
random=Random(8758)

def pair(a,b):
    return (((a>>2)&b)^((b>>2)&a)).bit_count()%2
def sym(a,b):
    return pair(a&15,b&15)^pair(a>>4,b>>4)
def clash(x,y):
    return sum(pair(x.get(i,0),v) for i,v in y.items())%2
def event(a,b,R,f,g):
    i,h=divmod(a,5);j,l=divmod(b,5)
    if h<4 and l==4:
        return b,a,1,(f[j-i]>>(4*(h%2)))&15
    if h==4 and l<4 and R.get(i,0):
        return a,b,4,(g[j-i-1]>>(4*(l%2)))&15
    return None
def backward(i,a,gates):
    P={5*i:a&15,5*i+1:a>>4}
    for t,(bus,q,ctrl,gate) in gates:
        if t>=10*i:continue
        c,d=P.get(bus,0),P.get(q,0)
        P[bus]=c^(ctrl if pair(d,gate) else 0)
        P[q]=d^(gate if pair(c,ctrl) else 0)
    return P

n=5
tested=0
for trial in range(4):
    f,g=([random.randrange(256) for _ in range(30)] for _ in range(2))
    R={i:random.randrange(2) for i in range(-15,16)}
    gates=[]
    for a in range(-10*n,5*n+1):
        for b in range(a+1,10*n+1):
            t=a+b-1
            if 0<=t<10*n:
                assert (t-(b-a-1))%2==0
                ev=event(a,b,R,f,g)
                if ev:gates.append((t,ev))
    gates.sort(reverse=True)
    P={(i,1<<a):backward(i,1<<a,gates) for i in range(n+1) for a in range(8)}
    for (i,a),x in P.items():
        for (j,b),y in P.items():
            if j<=i:continue
            expected=sum(R[s]*sym(a,f[s-i])*sym(b,g[j-s-1]) for s in range(i,j))%2
            assert clash(x,y)==expected
            tested+=1
print("Conditional Pauli commutators checked",tested)

count=0
for length in range(4,8):
    for seq in product(range(4),repeat=length):
        signs=[a>b for a,b in zip(seq,seq[1:]+seq[:1]) if a!=b]
        if sum(a!=b for a,b in zip(signs,signs[1:]+signs[:1]))>4:continue
        # Coefficients from basis vectors with one parity relation per time.
        active={u:[i for i,v in enumerate(seq) if u==v] for u in range(4)}
        labels=[]
        for i,u in enumerate(seq):
            inds=active[u]
            labels.append(1<<i if i!=inds[-1] else sum(1<<p for p in inds[:-1]))
        edges=[sum(1<<(i+length*j) for i in range(length) for j in range(length) if ((ab>>i)&1) and ((cd>>j)&1))
               for ab,cd in product(labels,repeat=2)]
        for s in range(3):
            mat=0
            for j,b in enumerate(seq):
                for i,a in enumerate(seq[:j]):
                    if a>s>=b: mat^=edges[j*length+i]
            lines={(mat>>(length*i))&((1<<length)-1) for i in range(length)}-{0}
            assert len(lines)<=1
        count+=1
print("Two-fold lists including plateaus checked",count)
r=1/128
assert r*log(256*6*e/r)<.12
assert sum(2*n*exp(-.16*n) for n in range(128,10000))<.001
print("Entropy exponent < 0.12 and union-bound tail small")
