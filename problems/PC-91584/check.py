"""Exact polynomials through h^2, canonical signed-axis patterns."""
from collections import deque

def patterns(length, steps=(), axes=0, repeats=0):
    if len(steps) == length:
        yield steps, axes, repeats
        return
    yield from patterns(length,steps+(axes+1,),axes+1,repeats)
    if repeats < 2:
        for axis in range(1,axes+1):
            for e in (axis,-axis):
                yield from patterns(length,steps+(e,),axes,repeats+1)

def expectation(length,f):
    total = [0]*3
    count = 0
    for word,k,r in patterns(length):
        count += 1
        value = f(word)
        if value == 0:
            continue
        weight=[0]*3
        weight[r]=1
        for i in range(k):
            weight[2]-=2*i*weight[1]
            weight[1]-=2*i*weight[0]
        for j in range(3):
            total[j]+=value*weight[j]
    print("length",length,"patterns",count,"coefficients",total)
    return total

def pos(word):
    x=[0]*(1+max(map(abs,word),default=0))
    for a in word:
        x[abs(a)]+=1 if a>0 else -1
    return tuple(x)

def closes(word):
    return not any(pos(word))

def metric(word):
    n=len(word)
    d=[0]+[n+1]*n
    queue=deque([0])
    while queue:
        i=queue.popleft()
        for step in (-1,1,-2,2,-4,4):
            j=i+step
            cost=int(abs(step)==1)
            if 0<=j<=n and d[j]>d[i]+cost:
                if cost or closes(word[min(i,j):max(i,j)]):
                    d[j]=d[i]+cost
                    queue.append(j)
    return d[-1]

def capacity(word):
    x,z,y=word[:4],word[4:8],word[8:]
    for k in (2,4):
        if closes(x[:k]) or closes(z[:k]):
            return 0
        for i in range(1,k):
            if any(closes(z[:i]+tuple(-a for a in path[:k-i])) for path in (x,y)):
                return 0
    return 1

g=expectation(18,lambda word: metric(word)-metric(word[:-1]))
k=expectation(11,capacity)
assert g==[1,-2,-4]
assert k==[1,-4,-5]
square=[sum(g[i]*g[r-i] for i in range(r+1)) for r in range(3)]
assert [x-y for x,y in zip(square,k)]==[0,0,1]
print("gamma^2 - kappa has leading coefficient 1 at order 2")
