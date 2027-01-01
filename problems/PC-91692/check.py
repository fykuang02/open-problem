"""Finite deterministic checks of priority queues and count bounds."""
from fractions import Fraction as F
from itertools import product
from random import Random


def offer(state, arrival, service, u, q):
    """Prefix queues, numbered 1,...,k. A zero input means no arrival."""
    k = len(state)
    out = 0
    updated = []
    for j,h in enumerate(state,1):
        incoming = 0 < arrival <= j
        served = service and (incoming or u >= q**h)
        if served and out == 0:
            out = j
        assert bool(served) == (0 < out <= j)
        updated.append(h+int(incoming)-int(served))
    assert min(updated)>=0 and sorted(updated)==updated
    return tuple(updated),out if out else (k+1 if service else 0)


def project():
    count = 0
    q = F(2,5)
    for h in product(range(5),repeat=3):
        if sorted(h)!=list(h):
            continue
        for a,svc,u in product(range(4),range(2),range(17)):
            new,out = offer(h,a,svc,F(u,17),q)
            for j in range(3):
                single,dep = offer([h[j]],int(0<a<=j+1),svc,F(u,17),q)
                assert (single[0],dep==1)==(new[j],0<out<=j+1)
            count += 1
    print("three-class decisions, projected decisions",count,3*count)


def reflection():
    c = 0
    q = F(1,2)
    for h0 in range(4):
        for steps in product(range(8),repeat=4):
            h = h0
            K = diff = reg = marks = 0
            for code in steps:
                a,svc,u = code%2, (code//2)%2, F(code//4,2)
                new,out = offer((h,),a,svc,u,q)
                if out == 2:
                    K = max(K,h)
                    marks += 1
                diff += svc-a
                reg = max(reg,diff-h0)
                assert 0 <= marks-reg <= K+1
                h = new[0]
                assert h == h0-diff+marks
            c += 1
    print("reflection paths",c)


def flow():
    rng = Random(1234)
    for trial in range(512):
        q = .37
        states = [tuple(sorted(rng.randrange(7) for _ in range(j))) for j in range(1,4)]
        start = [list(h) for h in states]
        c = [0]*5
        total = [0]*4
        for _ in range(256):
            z,y,r,s = bits = [int(rng.random()<p) for p in [.33,.41,.46,.5]]
            total = [a+b for a,b in zip(total,bits)]
            a = z
            for i,d in enumerate((y,r,s)):
                states[i],a = offer(states[i],a,d,rng.random(),q)
            c[a] += 1
            up = total[1]+start[1][1]+start[2][1]-states[1][1]-states[2][1]
            low = total[0]+sum(v[0] for v in start)-sum(v[0] for v in states)
            assert c[1]+c[2] == up and c[1]==low
            bound = total[1]-total[0]-states[1][1]-states[2][2]-sum(v[0] for v in start)
            assert c[2]>=bound
    print("projected flow inequalities across slots",512*256)


def adjacent():
    q=F(3,10)
    b=F(1,5)
    for root in (10,100,1000):
        w=b/root
        # Density q+2(1-q)(w0-w1), with mean difference 2w.
        event=w*w*(q+4*(1-q)*w)
        reversed_order=w*w
        assert event < reversed_order
        print("n, scaled tag mass, reversed mass",root**2,float(root**2*event),float(root**2*reversed_order))


if __name__=="__main__":
    project()
    reflection()
    flow()
    adjacent()
