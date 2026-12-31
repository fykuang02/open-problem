"""Integer witness verification for the five-site bound, plus path constants."""
from fractions import Fraction as F
from math import comb, isqrt


def sector(m):
    states = []
    for a in range(m//4+1):
        for b in range(a,(m-a)//3+1):
            for c in range(b,(m-a-b)//2+1):
                for d in range(c,m-a-b-c+1):
                    states.append((m-a-b-c-d,a,b,c,d))
    index = {s:k for k,s in enumerate(states)}
    rows, D, H = [], [], []
    for i, *leaves in states:
        h = 5*i+m
        H.append(h)
        D.append(87*i + 25*m + 280*i*i + 48*sum(x*x for x in leaves) - 4*h*h)
        row = []
        for a,j in enumerate(leaves):
            for direction, occ in ((1,i),(-1,j)):
                if occ:
                    nxt = leaves.copy()
                    nxt[a] += direction
                    key = (i-direction, *sorted(nxt))
                    row.append((index[key],68*occ))
        rows.append(row)
    return rows, D, H


def verify(rows, diag):
    assert min(diag)>0
    g = [1]*len(rows)
    for _ in range(3000):
        changed = False
        for k,row in enumerate(rows):
            need = 1 + sum(c*g[j] for j,c in row)//diag[k]
            if need>g[k]:
                changed = True
                g[k] = need
        if not changed:
            break
    assert min(g)>0 and all(diag[k]*g[k]>sum(c*g[j] for j,c in row)
                            for k,row in enumerate(rows))
    return len(rows)


total = 0
for m in range(1,24):
    rows, D, H = sector(m)
    if m<12:
        for k in range(m,6*m+1):
            total += verify(rows, [d+4*(k-h)**2-1 for d,h in zip(D,H)])
    else:
        total += verify(rows, D)
    print("m =",m,"orbits =",len(rows))
print("strict row inequalities:",total)
assert 2048*24**2-48000*24-13689>0 and 2*2048*24>48000

M = 9
coeff = [comb(2*M,i) for i in range(2*M+1)]
den = 4**M
m1 = F(sum(abs(i-M)*c for i,c in enumerate(coeff)),den)
m2 = F(sum((i-M)**2*c for i,c in enumerate(coeff)),den)
ib_upper = 2 - F(2*sum(isqrt(c*d*10**12) for c,d in zip(coeff,coeff[1:])),den*10**6)
assert m1 < F("1.67") and m2 == F("4.5") and ib_upper < F(".055")
assert F(coeff[9],den) > F(".18")
assert F(".2")*F(".9")**9 < F(".08")
assert 4*F(".08")+F(".08")**2 < F(".327")
qcost = 4*F(".327")*F("1.76")+F(".01")*(1+F(".36")/16)
assert qcost-4*F(".18") < F("1.61") and qcost < F("2.32")
base = F("3.73")
assert base + 1/base - 2 > F("1.995")
assert F(".30")**2*F("1.94")*F("5.94") > 1
assert F("4.2")*F("1.67")+F(".30")*F("1.61")<F("7.5")
assert F("4.2")**2 < 2*F("2.97")**2
assert F("4.47")**3 < 5*F("2.62")**3
assert F("2.97")/6+F(".30")*F("2.32") < F("1.2")


def exp_upper(x):
    # Terms after order 39 have successive ratios at most x/41.
    term, total = F(1), F(0)
    for j in range(1,41):
        total += term
        term = term*x/j
    return total+term/(1-x/41)


assert exp_upper(F("7.5")) < 1900 and exp_upper(F("1.2")) < 4
print("m1 =",m1,"m2 =",m2,"I upper =",ib_upper)
