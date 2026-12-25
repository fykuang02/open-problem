"""Recompute all numerical inputs to both endpoints. Offline, Python 3.10+."""

import sys
import subprocess
from pathlib import Path
from fractions import Fraction as F


def bounds(r):
    u = (r - 1) / (r + 1)
    assert 0 < u < F(1, 4)
    a = sum(u ** (2 * i + 1) / (2 * i + 1) for i in range(24))
    e = u**49 / (49 * (1 - u * u))
    assert 0 < e < F(1, 10**30)
    return a, a + e


def run():
    if sys.flags.optimize:
        raise SystemExit("Run without -O or -OO")
    folder = Path(__file__).resolve().parent
    for name in ["lower/check.py", "upper/green.py", "upper/check.py"]:
        print("Running", name, flush=True)
        subprocess.run([sys.executable, "-B", "-u", name], cwd=folder, check=True)
    a, b = F(15427, 10000), F(79107, 50000)
    L, H = bounds(a)[0], bounds(b)[1]
    c, d = F("0.2230781223"), F("0.0063110583")
    assert F("0.2167670640") == c - d < L < H < c + d == F("0.2293891806")
    print("PASS. 1.54270 < exp(2 K_c) <= 1.58214")
    print("PASS. 0.2167670640 < K_c < 0.2293891806")
    print("Center 0.2230781223, absolute error < 0.0063110583")
    prev_a, prev_b = F(154204179, 10**8), F(3775, 2386) - F(12, 10**10)
    prev_L, prev_H = bounds(prev_a), bounds(prev_b)
    assert prev_a < a < b < prev_b
    assert (H - L) < (prev_H[0] - prev_L[1]) * F(98324, 100000)
    assert bounds(b)[0] - bounds(a)[1] > (prev_H[1] - prev_L[0]) * F(98323, 100000)
    print("Relative width reduction vs #4746 is between 1.676% and 1.677%.")
    print("PASS. All local numerical checks completed. See proof files for analytic inputs.")


if __name__ == "__main__":
    run()
