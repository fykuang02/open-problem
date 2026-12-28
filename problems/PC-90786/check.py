"""Taylor coefficients from one local nearest-neighbor observable."""
from collections import defaultdict
from fractions import Fraction as Q

def solve(L, degree=4):
    def nbr(i):
        x,y = divmod(i,L)
        return [((x+u)%L)*L+(y+v)%L for u,v in [(0,1),(0,-1),(1,0),(-1,0)]]

    # K has its factor -i stripped. Each higher source has zero constant.
    # Indices are sparse tuples (site, integer charge).
    series = {0: {((0,1),(j,-1)):Q(1) for j in nbr(0)}}
    ans = {}
    for d in range(degree+1):
        nxt = defaultdict(lambda:defaultdict(Q))
        for j,group in series.items():
            trace = Q(0)
            for conf, val in group.items():
                if not val: continue
                n = dict(conf)
                scale = val/sum(x*x for x in n.values())
                if len(n)==2 and n[min(n)] in (1,-1) and max(n) in nbr(min(n)):
                    trace += scale
                if d == degree: continue
                for u,v in {tuple(sorted((x,y))) for x in n for y in nbr(x)}:
                    r,s = n.get(u,0), n.get(v,0)
                    for sign in (1,-1):
                        m = n.copy()
                        m[u],m[v] = r+sign,s-sign
                        key = tuple(sorted((i,x) for i,x in m.items() if x))
                        if not key: continue
                        if r!=s: nxt[j][key] -= scale*sign*(r-s)/2
                        if r!=-s: nxt[j+1][key] += scale*(r+s)/4
            if j%2:
                assert not trace
            elif trace:
                ans[d-j,j] = (-1)**(j//2)*trace
        series = nxt
    return ans

for L in [3,4,5,6,7,9]:
    coeff = solve(L)
    print("L =",L,"(epsilon power,a power)",", ".join(f"{k} {v}" for k,v in sorted(coeff.items())))
    assert coeff[0,0]==2 and coeff[0,2]==Q(-1,8)
    if L>=5: assert coeff[2,0]==Q(3,4)
    if L>=6: assert all((p+q)%2==0 for p,q in coeff)
    if L==7: ref=coeff
    if L==9: assert coeff==ref
print("quartic coefficient at lambda^2=6:",sum(v*6**(q//2) for (p,q),v in ref.items() if p+q==4))
