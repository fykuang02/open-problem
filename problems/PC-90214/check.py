"""Finite-field diagnostics for the twisted transport symbol."""
from itertools import product
from collections import defaultdict
from functools import lru_cache
P = 1009

def legal(w):
    return all(not (a in s and b in s) for a,b in zip(w,w[1:]) for s in ("UX","DX"))

@lru_cache(None)
def loc(w):
    v = "I"+w+"I"
    table = {"D":[('D',1),('I',1),('U',-1),('X',-2)],
             "U":[('U',1)],"X":[('X',1),('U',1)]}
    items = [("",1)]
    for j,c in enumerate(v):
        if c=="I":
            choices=[("I",1)]
            if (j and v[j-1] in "DX") or (j+1<len(v) and v[j+1] in "DX"):
                choices += [("X",-1),("U",-1)]
        else:
            choices=table[c]
        items = [(a+u,b*t) for a,b in items for u,t in choices if legal(a[-1:]+u)]
    return [(len(w)-len(w.lstrip("I"))-1,w.strip("I"),t) for w,t in items if w.strip("I")]

def B(v,a):
    d = defaultdict(int)
    for w,c in v.items():
        for pos,z,t in loc(w):
            d[z] += c*t*pow(a,-pos,P)
    return {w:c%P for w,c in d.items() if c%P}

def transpose(v,j=False):
    return {w.translate(str.maketrans("UD","DU")):(c*(-1)**((w.count("U")+w.count("D")) if j else 0))%P for w,c in v.items()}

def test(r,z,a,lam):
    V=[''.join(w) for n in range(1,r+1) for w in product("IUDX",repeat=n) if w[0]!="I" and w[-1]!="I" and legal(w)]
    pivots={}
    for w in V:
        # B(Q^[R]) - lambda J B(Q)^T J
        v=B(transpose({w:pow(z,w.count("U")-w.count("D"),P)}),a)
        for k,y in transpose(B({w:1},a),True).items():
            v[k]=(v.get(k,0)-lam*y)%P
            if v[k]==0: del v[k]
        while v:
            k=max(v,key=lambda s:(len(s),s))
            if k not in pivots:
                pivots[k]={s:c*pow(v[k],-1,P)%P for s,c in v.items()}
                break
            f=v[k]
            for u,c in pivots[k].items():
                v[u]=(v.get(u,0)-f*c)%P
                if not v[u]: del v[u]
    print(r,z,a,lam,len(V),len(V)-len(pivots))
    return len(V)-len(pivots)

if __name__=="__main__":
    print("range z spatial temporal columns nullity (mod 1009)")
    for z,a,lam in [(1,1,1),(3,-2,4),(-2,1,1),(4,1,-1),(7,8,9)]:
        assert test(5,z,a,lam)==0
    assert test(5,-1,1,1)>=2
