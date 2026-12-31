from math import prod
# Realize every labeled matching of times, then reconstruct it with a
# binary open/close word, preceding start gaps and return delays.
def pairs(v):
    if not v:
        yield []
        return
    for j in range(1,len(v)):
        for ps in pairs(v[1:j]+v[j+1:]):
            yield [(v[0],v[j])]+ps
for k in range(1,7):
    ts=[j*j+3 for j in range(1,2*k+1)]
    n=0
    for ps in pairs(ts):
        starts=dict(ps)
        prev=0
        records=[]
        for t in ts:
            records.append((t-prev,starts[t]-t) if t in starts else None)
            prev=t
        queue={}
        rebuilt=[]
        t=0
        for event in records:
            if event:
                s,d=event
                t+=s
                assert all(u>t for u in queue)
                queue[t+d]=t
            else:
                t=min(queue)
                rebuilt.append((queue.pop(t),t))
        assert sorted(rebuilt)==ps
        assert t<=sum(sum(q) for q in records if q)
        n+=1
    assert n==prod(range(1,2*k,2))
    print('pairs',k,'matched histories',n)
