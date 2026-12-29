"""H15 commutator sign test on a 4 by 4 torus. Use Python 3.10 or later.
The sparse vectors have Gaussian integer coefficients. The momentum fields
here are unnormalized so both sides acquire the same factor of 16.
"""
from itertools import product
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from audit_nambu import V, field, shift, dot, probe, plus, times, require


def add(out, mask, value):
    out[mask] = plus(out.get(mask, (0, 0)), value)


def act(psi, mu5):
    # Act directly on bit strings by 5(H-mu N), with mu5=5 mu.
    out = {}
    for mask, z in psi.items():
        doubles = (mask & (mask >> 1) & ((1 << (2*V))-1)//3).bit_count()
        add(out, mask, times(z, 40*doubles - mu5*mask.bit_count()))
        for a in range(2*V):
            if not (mask >> a) & 1:
                continue
            after = mask ^ (1 << a)
            parity = (mask & ((1 << a)-1)).bit_count()
            for dx, dy in product((-1, 0, 1), repeat=2):
                if dx == dy == 0:
                    continue
                b = 2*shift(a//2, dx, dy) + (a & 1)
                if (after >> b) & 1:
                    continue
                sign = (-1)**(parity + (after & ((1 << b)-1)).bit_count())
                add(out, after ^ (1 << b), times(z, sign*(1 if dx*dy else -5)))
    return out


def check(seed):
    psi = probe(seed)
    co = (1, 0, -1, 0)
    G = {m: act(psi, m) for m in (-5, 7, 15)}
    count = 0
    for q, k, l in product((0, 2), range(4), range(4)):
        x, y, t = co[k], co[l], co[(q-l) % 4]
        e5 = -10*(x+y) + 4*x*y
        f5 = -10*(x+t) + 4*x*t
        # Z = c_{k up} c_{q-k down}
        Zpsi = field(field(psi, -k, q-l, 1, None, False), k, l, 0, None, False)
        Zdpsi = field(field(psi, k, l, 0, None, True), -k, q-l, 1, None, True)
        up = [field(psi, k, l, 0, a, False) for a in (0, 1)]
        hole = [field(psi, -k, q-l, 1, a, True) for a in (0, 1)]
        for mu5, Gpsi in G.items():
            direct = plus(dot(Gpsi, Zpsi), times(dot(Zdpsi, Gpsi), -1))
            rhs = (0, 0)
            for i, j in product((0, 1), repeat=2):
                rhs = plus(rhs, times(dot(hole[j], up[i]), e5+f5-2*mu5+40*(i+j)))
            require(direct == rhs)
            count += int(bool(rhs[0]) and bool(rhs[1]))
    return count


if __name__ == "__main__":
    count = sum(check(seed) for seed in (12, 24, 36))
    require(count >= 250)
    print("PASS 288 stationarity commutators,", count, "nonzero in both complex components")
