"""Binary support arithmetic for the prism exchange and its three cleaners."""
o=(0,0,0)
g={o,(1,0,0)}
f={o,(0,1,0),(0,2,0),(0,0,1)}
def mul(P,Q):
    ans=set()
    for x,y,z in P:
        for a,b,c in Q:
            ans.symmetric_difference_update({(x+a,y+b,z+c)})
    return ans
def boundary(A):
    return mul(g,A[0])^mul(f,A[1])
def add(A,B):
    return tuple(a^b for a,b in zip(A,B))
def cycle(T):
    return mul(f,T),mul(g,T)
def radius(X):
    return min(max(map(abs,p)) for p in X[0]|X[1])
for s in (8,16,32,64):
    B={o}
    for _ in range(s-1):B=mul(f,B)
    assert mul(f,B)=={(s*x,s*y,s*z) for x,y,z in f}
    A={(a,0,0) for a in range(s)}
    C={(a,0,0) for a in range(-s,0)}
    arms=[(A,set()),(set(),B),(C,set())]
    u,v=cycle(mul(A,B)),cycle(mul(C,B))
    for i,j,K in [(0,1,u),(1,2,v),(0,2,add(u,v))]:
        assert boundary(arms[i])&boundary(arms[j])=={o}
        assert not boundary(K)
        assert radius(add(add(arms[i],arms[j]),K))>=s
    print('s',s,'transverse weight',len(B),'min cleaned radius >=',s)
