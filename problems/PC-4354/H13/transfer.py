"""Charge-blocked physical contractions. See TRANSFER.md and ROUNDING.md."""
from collections import defaultdict
import numpy as np

Q = (0,129,127,256)
PERIOD = 128*14
P = np.diag([1.,-1.,-1.,1.])
C = np.zeros((2,4,4))
C[0,0,1] = C[0,2,3] = C[1,0,2] = 1
C[1,1,3] = -1
I = np.eye(4)


def entries(op):
    return [(p,q,int(op[p,q])) for p in range(4) for q in range(4) if op[p,q]]


def close(left,right):
    v = 0.
    for k in left.keys() & right.keys():
        v += float(left[k].reshape(-1) @ right[k].reshape(-1))
    return v


class Strip:
    def __init__(self,T,R):
        self.sides = []
        self.right = []
        self.id = []
        for j in range(32):
            i = j%16
            offset = (j//16)*PERIOD
            fwd,back = {},{}
            for (l,p,r),a in T[i].items():
                fwd[l+offset,p] = (r+offset,a.T)
                back[r+offset,p] = (l+offset,a)
            self.sides.append((fwd,back))
            self.right.append({(a+offset,b+offset):x for (a,b),x in R[i+1].items()})
            self.id.append({(a+offset,a+offset):np.eye(x.shape[0]) for (a,b),x in R[i].items()})

    def step(self,x,j,terms,back=False):
        lookup = self.sides[j][back]
        out = {}
        for (a,b),m in x.items():
            for p,q,sign in terms:
                u = lookup.get((a,p))
                if u is None:
                    continue
                w = lookup.get((b,q))
                if w is None:
                    continue
                dest = u[0],w[0]
                block = (u[1] @ m) @ w[1].T
                if sign < 0:
                    block = -block
                if dest in out:
                    out[dest] += block
                else:
                    out[dest] = block
        return out

    def bare(self):
        # One cell. Each oriented positive displacement counted once.
        e = 0.
        for i in range(16):
            e += 8*close(self.step(self.id[i],i,[(3,3,1)]),self.right[i])
            for c in C:
                start = self.step(self.id[i],i,entries(c.T @ P))
                for j in range(i+1,i+5):
                    if j==i+4 or (j==i+1 and i%4!=3):
                        e -= 2*close(self.step(start,j,entries(c)),self.right[j])
                    if j<i+4:
                        start = self.step(start,j,entries(P))
        return e

    def four(self,sites,leg=None):
        # leg=(physical index, spin) places an external creator
        # before the matrix unit on the four retained edge sites.
        split = (sites[1]+sites[2]+1)//2
        special,spin = leg if leg is not None else (-1,None)
        if not sites[0]<sites[1]<sites[2]<sites[3] or special in sites:
            raise ValueError('support')
        def sides(back):
            seq = (range(sites[3],split-1,-1) if back else range(sites[0],split))
            x0 = self.right[sites[3]] if back else self.id[sites[0]]
            def walk(k,x,par,word):
                if not x:return
                if k==len(seq):
                    yield (word[::-1] if back else word),x
                    return
                j = seq[k]
                if j in sites:
                    for p in range(4):
                        sign = int(P[p,p]) if j<special else 1
                        for q in range(4):
                            y = self.step(x,j,[(p,q,sign)],back)
                            yield from walk(k+1,y,par^((p^q) in (1,2)),word+((p,q),))
                else:
                    odd = int(j==special)
                    if odd:
                        power = 1 ^ par ^ int(back)
                        op = C[spin].T @ (P if power else I)
                    else:
                        op = P if par else I
                    y = self.step(x,j,entries(op),back)
                    yield from walk(k+1,y,par^odd,word)
            return walk(0,x0,0,())
        def group(back):
            cols = defaultdict(list)
            for word,x in sides(back):
                key = next(iter(x))
                cols[key[0]-key[1]].append((word,x))
            return cols

        # Put the smaller environments in memory first. Only the left
        # and right word groups with equal charge difference can meet.
        left = group(False)
        out = np.zeros((4,)*8)
        for w,y in sides(True):
            key = next(iter(y))
            for z,x in left.get(key[0]-key[1],[]):
                a,b = zip(*(z+w))
                out[a+b] = close(x,y)
        return out.reshape(256,256)


def flip(a):
    # Simultaneous spin swap, including the sign on a doubly occupied site.
    perm = np.array([0])
    sign = np.array([1])
    for _ in range(4):
        perm = (4*perm[:,None] + np.array([0,2,1,3])).ravel()
        sign = (sign[:,None]*np.array([1,1,1,-1])).ravel()
    return a[np.ix_(perm,perm)]*sign[:,None]*sign


def groups(strip,origin=0):
    for i in (0,2):
        x = i*4
        yield 'up'+str(i),strip.four([x+2,x+3,x+6,x+7])
        yield 'low'+str(i),flip(strip.four([x,x+1,x+4,x+5]))
        yield 'topE'+str(i),strip.four([x+3,x+7,x+11,x+15])
        yield 'botE'+str(i),flip(strip.four([x,x+4,x+8,x+12]))
    yield from legs(strip,origin)


def legs(strip,origin):
    for top in (True,False):
        sites = [origin*4+4*k+(3 if top else 0) for k in range(4)]
        for j in (1,2):
            for s in (0,1):
                leg = sites[j]+(-1 if top else 1),s if top else 1-s
                a = strip.four(sites,leg)
                yield ('t' if top else 'b')+str(j)+str(s),a if top else flip(a)
