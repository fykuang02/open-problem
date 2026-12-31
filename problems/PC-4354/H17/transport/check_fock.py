"""Exact small Fock-space checks using the row-major site, then spin order."""
from itertools import product

def require(b):
    if not b:
        raise ArithmeticError('Fock check failed')

def apply(state,mode,create):
    sign,n=state
    require(((n>>mode)&1)!=create)
    if (n% (1<<mode)).bit_count()%2:
        sign=-sign
    return sign,n^(1<<mode)

def digits(state,i):
    return (state[1]>>(2*i))&3

def move(state,x,y):
    # Vacancy x moves to y. Evaluate the actual electron operators.
    s=digits(state,y)
    require(digits(state,x)==0 and s in [1,2])
    return apply(apply(state,2*y+s-1,0),2*x+s-1,1)

def fill(state,exempt,order):
    for i in order:
        if i==exempt: continue
        t=digits(state,i)
        if t==0:
            state=apply(state,2*i,1)
        elif t==3:
            state=apply(state,2*i+1,0)
    return state

def section_test():
    # 2 x 3 including all empty, single and double patterns.
    # Compare every directed matrix element with the spectator embedding.
    count=blocked=0
    for n in range(4**6):
        v=(1,n)
        for x in range(6):
            if digits(v,x)!=0: continue
            for y in range(6):
                if y==x: continue
                if digits(v,y) in (0,3):
                    blocked+=1
                    continue
                for order in (range(6),range(5,-1,-1)):
                    require(move(fill(v,x,order),x,y)==fill(move(v,x,y),y,order))
                    count+=1
    require(count==30720 and blocked==7680+7680)
    print('Two spectator orders, signed one-hop identities',count,'blocked directions',blocked)

def route_test():
    # Straight three-step displacement and a (2,1) displacement.
    tests=0
    for word in ('URRDRDLLURULLDRDRRU','URRDLULDRRU'):
        p=(0,0)
        sites={p}
        path=[p]
        for letter in word:
            dx,dy={'U':(0,1),'R':(1,0),'D':(0,-1),'L':(-1,0)}[letter]
            p=p[0]+dx,p[1]+dy
            sites.add(p)
            path.append(p)
        idx={p:i for i,p in enumerate(sorted(sites,key=lambda p:(p[1],p[0])))}
        path=[idx[p] for p in path]
        x,y=path[0],path[-1]
        others=[i for i in range(len(sites)) if i not in (x,y)]
        for spin in (1,2):
            for pattern in product(range(4),repeat=min(4,len(others))):
                pattern=pattern+(2,)*(len(others)-len(pattern))
                v=(1,(spin<<(2*y))+sum(t<<(2*i) for i,t in zip(others,pattern)))
                z=fill(v,x,range(len(sites)))
                for a,b in zip(path,path[1:]):
                    z=move(z,a,b)
                require(z==fill(move(v,x,y),y,range(len(sites))))
                tests+=1
    print('Complete words including spectator sites, signed identities',tests)

if __name__=='__main__':
    section_test()
    route_test()
