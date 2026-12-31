from fractions import Fraction as F
from math import sinh, log

def test(xs, ts):
    costs = []
    for a, b, t in zip(xs, xs[1:], ts):
        slope = F(b-a, t)
        exact = slope * (F(1, a)-F(1, b))
        assert exact == F((b-a)**2, a*b*t)
        costs.append(exact)
    j = abs(log(xs[-1] / xs[0]))
    m = len(ts)
    lower = (2*m*sinh(j/(2*m)))**2 / sum(ts)
    assert sum(costs) + 1.e-12 >= lower
    print(f"segments {m}, cost {float(sum(costs)):.8f}, bound {lower:.8f}")

test([81, 27, 9, 3, 1], [2]*4)
test([81, 19, 25, 8, 2, 1], [2, 1, 4, 3, 1])
test([1, 3, 9, 27, 81], [1, 3, 2, 4])
