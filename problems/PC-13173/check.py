"""Enumerate sector restrictions without imposing a seam."""
from math import factorial,prod


def count(n):
    N=2*n
    # Current row is y. The unconstrained diagonal end is at x=y.
    def rows(y,prev):
        if y>N:
            yield ()
            return
        left,right=y,(N+y)//2
        # each step relates x to x-1, and to x and x-1 on previous row
        def one(x,prefix):
            if x>right:
                yield tuple(prefix)
                return
            low=max([v for v in (prev.get(x),prev.get(x-1),prefix[-1] if prefix else None) if v is not None] or [0])
            high=min([v+1 for v in (prev.get(x),prev.get(x-1),prefix[-1] if prefix else None) if v is not None] or [0])
            if y==0:low=high=0
            for v in range(low,high+1):
                yield from one(x+1,prefix+[v])
        for row in one(left,[]):
            for tail in rows(y+1,dict(enumerate(row,left))):
                yield (row,)+tail
    def clip(h):
        return tuple(tuple(min(y//2,max(0,x-n,v)) for x,v in enumerate(row,y)) for y,row in enumerate(h))
    def record(h):
        out=[]
        for y,row in enumerate(h):
            delta=row[-1]-y//2
            if not delta:
                out.append((0,0,()))
                continue
            a=next(i for i,v in enumerate(row) if (v>y//2 if delta>0 else v<i+y-n))
            defects=tuple(i for i in range(a+1,len(row)) if row[i]-row[i-1]!=(delta<0))
            assert len(defects)<abs(delta)
            out.append((delta,a,defects))
        return tuple(out)
    seen=set()
    fixed=set()
    image=set()
    for h in rows(0,{}):
        m=clip(h)
        image.add(m)
        if all(row[-1]==y//2 for y,row in enumerate(h)):
            assert m==h
            fixed.add(h)
        code=(m,record(h))
        assert code not in seen
        seen.add(code)
    assert image==fixed
    assert len(fixed)*prod(factorial(n+i) for i in range(n))==prod(factorial(3*i+1) for i in range(n))
    print("side",N,"raw sectors",len(seen),"images",len(image))


if __name__=="__main__":
    for n in (1,2,3,4):
        count(n)
