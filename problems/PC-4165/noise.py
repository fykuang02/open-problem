"""Independent stationary samples for the conditional circuit stability test."""
from pathlib import Path
import sys
import argparse
import csv
import numpy as np
from numba import njit
sys.path.insert(0, str(Path(__file__).resolve().parent))
from honeycomb import sample


def spin_lift(D, coin):
    # Face (x,t) has black vertices (x,t), (x+1,t), (x,t-1).
    # Its positive coordinate neighbors share edges of types 0,2,1.
    s = np.ones_like(D, dtype=np.int8)
    s[:, 0] = np.cumprod(np.r_[coin, np.where(D[:-1, 0] == 2, 1, -1)])
    s[:, 1:] = s[:, :1]*np.cumprod(np.where(D[:, 1:] == 0, 1, -1), axis=1)
    assert np.all((s == np.roll(s, 1, axis=1)) == (D == 0))
    assert np.all((s[1:] == s[:-1]) == (D[:-1] == 2))
    assert np.all((s[1:] == np.roll(s[:-1], 1, axis=1)) == (D[:-1] == 1))
    return s


@njit
def update(s, color, coins):
    H, W = s.shape
    for t in range(1, H - 1):
        for x in range((color - t) % 3, W, 3):
            left, right = (x - 1) % W, (x + 1) % W
            u = s[t, right]
            if (u == s[t+1, x] == s[t-1, left] ==
                    -s[t+1, right] == -s[t, left] == -s[t-1, x]):
                s[t, x] = coins[t, x]


@njit
def positive(s, X, T, r):
    # Absence of a negative arm after setting both complementary regions
    # negative. Flood the triangular graph using x^2 - xt + t^2.
    W = s.shape[1]
    R = 4*r
    m = 2*R + 2
    side = 2*m + 1
    seen = np.zeros((side, side), np.uint8)
    q = np.empty((side*side, 2), np.int64)
    q[0] = (0, 0)
    seen[m, m] = 1
    front, back = 0, 1
    while front < back:
        x, t = q[front]
        front += 1
        for dx, dt in ((1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)):
            a, b = x+dx, t+dt
            if seen[a+m, b+m]:
                continue
            seen[a+m, b+m] = 1
            d = a*a - a*b + b*b
            if d > R*R:
                return 0
            if d < r*r or s[T+b, (X+a) % W] < 0:
                q[back] = (a, b)
                back += 1
    return 1


@njit
def outcomes(s, previous, r):
    H, W = s.shape
    # Observation centers may overlap. The unit of replication is a full
    # cylinder sample, not any one of its centers.
    count, hits, changed = 0, 0, 0
    offset = 6*r + 3
    for t in range(offset, H-offset, 2*r):
        for x in range(0, W, 2*r):
            now = positive(s, x, t, r)
            base = positive(previous, x, t, r)
            count += 1
            hits += base
            changed += int(now != base)
    return count, hits, changed


def verify():
    s = np.ones((150, 192), np.int8)
    for r in (2, 4, 8):
        assert positive(s, 0, 74, r)
        assert not positive(-s, 0, 74, r)
        s[74, :4*r + 1] = -1
        assert not positive(s, 0, 74, r)
        s[74, :] = 1


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    parser.add_argument("--trials", default=40, type=int)
    args = parser.parse_args()
    W = 192
    verify()
    with open(args.output, "x", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["replicate", "radius", "rounds", "count", "positive", "changed"])
        for i in range(args.trials):
            gen = np.random.default_rng([416523, W, i])
            D = sample(W, 8*W, gen)
            spins = spin_lift(D, gen.choice([-1, 1]))
            base = spins.copy()
            for j in range(1, 13):
                update(spins, (j-1) % 3, 2*gen.integers(0, 2, spins.shape, dtype=np.int8)-1)
                if j in (1, 3, 12):
                    for r in (2, 4, 8, 12, 16):
                        writer.writerow([i, r, j, *outcomes(spins, base, r)])
            f.flush()
            if (i+1) % 10 == 0:
                print("completed", i+1, flush=True)


if __name__ == "__main__":
    main()
