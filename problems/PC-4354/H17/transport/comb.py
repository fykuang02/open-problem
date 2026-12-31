"""Integer checks for two right-angle bends, with both vertical orientations.

Use python -IBS comb.py. No imports from other project files.
"""
from collections import Counter
from itertools import product

D = {'U': (0,1), 'D': (0,-1), 'R': (1,0), 'L': (-1,0)}
inv = str.maketrans('UDRL', 'DULR')
def require(test):
    if not test:
        raise ArithmeticError('puzzle check failed')
def reverse(w):
    return w[::-1].translate(inv)
def simplify(w):
    s=[]
    for step in w:
        if s and reverse(step)==s[-1]:
            s.pop()
        else:
            s.append(step)
    return ''.join(s)
def path(p,w):
    yield p
    for ch in w:
        dx,dy=D[ch]
        p=(p[0]+dx,p[1]+dy)
        yield p

def flow(points):
    """Signed edge multiplicities. Each undirected edge is sorted."""
    ans=Counter()
    for x,y in zip(points,points[1:]):
        require(abs(x[0]-y[0])+abs(x[1]-y[1])==1)
        ans[min(x,y),max(x,y)] += 1 if x<y else -1
    return ans

def check(a,b,c,sign):
    d=a+b+c
    k=(d-1)//2
    require(min(a,b,c)>0 and a%2==b%2==c%2==1 and sign in (1,-1))
    A=(-a,0)
    C=(c,b*sign)
    def orient(w):
        return w if sign>0 else w.translate(str.maketrans('UD','DU'))
    P='R'*a+'U'*b+'R'*c
    pts=list(path(A,orient(P)))
    require(pts[-1]==C and len(set(pts))==d+1)
    bypass={'RR':('URRD','DRRU'),'UU':('LUUR','RUUL'),
            'RU':('UR',None),'UR':(None,'RU')}
    words=[[],[]]
    sites=[set(),set()]
    for i in range(d-1):
        part=i%2
        w=bypass[P[i:i+2]][part]
        require(w is not None)
        words[part].append(w)
        v=list(path(pts[i],orient(w)))
        require(v[-1]==pts[i+2] and not set(v[1:-1]).intersection(pts))
        sites[part].update(v)
    require(sites[0].isdisjoint(sites[1]))
    T,B=words
    require(len(T)==len(B)==k)
    raw=(''.join(T)+''.join(P[2*j]+reverse(B[j-1])+P[2*j-1]+reverse(T[j-1])
                             for j in range(k,0,-1))+P[0]+''.join(B))
    require(len(raw)==9*d-16)
    word=simplify(raw)
    require(len(word)<=7*d-10+2*(a>1)+2*(c>1))
    route=list(path(A,orient(word)))
    require(route[-1]==C)
    require(all(-a<=x<=c and -1<=sign*y<=b+1 for x,y in route))
    labels={v:v for v in set(route).union(pts)}
    for x,y in zip(route,route[1:]):
        require(labels[x]==A)
        labels[x],labels[y]=labels[y],labels[x]
    require({v:t for v,t in labels.items() if v!=t}=={A:C,C:A})
    # The complete signed edge count, not just the total displacement.
    require(flow(route)==flow(pts))
    # Go via a fixed root (0,4) on the common vertical line instead.
    delta=C[1]-4
    rooted='R'*a+'U'*4+('U' if delta>=0 else 'D')*abs(delta)+'R'*c
    require(flow(route)==flow(list(path(A,rooted))))
    return len(word)

if __name__=='__main__':
    lengths=Counter(check(a,b,c,s) for a,b,c in product(range(1,20,2),repeat=3)
                    for s in (-1,1))
    print('Two-bend exchanges, both orientations:',sum(lengths.values()))
    print('Minimum and maximum reduced lengths:',min(lengths),max(lengths))
    print('Disjoint supports, endpoints, length, net flow and fixed-root factorization passed.')
