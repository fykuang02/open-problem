"""Summarize at the level of independent cylinder replicates."""
import csv
import math
from pathlib import Path
from statistics import mean, stdev
import argparse

root = Path(__file__).resolve().parent


def read(file):
    with (root/file).open(encoding="ascii") as f:
        return [dict((k, int(v)) for k, v in row.items()) for row in csv.DictReader(f)]


def summary(x):
    return mean(x), stdev(x)/math.sqrt(len(x))


def loops(w, count):
    data = read(f"w{w}.csv")
    sizes = [r for r in (2, 4, 8, 16, 32, 64) if 4*r <= w]
    assert len(data) == count * len(sizes)
    old = None
    for r in sizes:
        rows = [row for row in data if row["lower"] == r]
        assert [row["replicate"] for row in rows] == list(range(count))
        assert all(row["width"] == w and row["usable"] ==
                   8*w - math.ceil(4*r/math.sqrt(3.0)) - 3 for row in rows)
        areas = [row["area"] / (math.log(2)*w*row["usable"]) for row in rows]
        length = [row["length"] / (w*row["usable"]) for row in rows]
        intensity, error = summary(areas)
        c = sum(row["count"] for row in rows)
        dim = "      --       --"
        if old is not None:
            a = mean(length)
            b = mean(old)
            d = 2 + math.log2(a/b)
            residuals = [(x/a - y/b) / math.log(2) for x, y in zip(length, old)]
            err = summary(residuals)[1]
            dim = f"{d:8.4f} {err:8.4f}"
        print(f"{w:3} {count:3} {r:3} {c:7}   {intensity:8.5f} "
              f"{error:8.5f}   {mean(length):8.5f} {dim}")
        old = length


def circuits():
    data = read("noise.csv")
    print("\nConditional redrawing on width 192, 40 further independent cylinders")
    print("  r    base   baseSE   change1     SE1   change3     SE3  change12    SE12")
    for r in (2, 4, 8, 12, 16):
        results = []
        original = None
        for j in (1, 3, 12):
            rows = [v for v in data if v["rounds"] == j and v["radius"] == r]
            assert [v["replicate"] for v in rows] == list(range(40))
            start = [v["positive"]/v["count"] for v in rows]
            if original is None:
                original = start
                results.append(summary(start))
            assert start == original
            results.append(summary([v["changed"]/v["count"] for v in rows]))
        print(f"{r:3} " + "  ".join(f"{m:7.5f} {se:7.5f}" for m, se in results))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--first-two", action="store_true")
    args = p.parse_args()
    print("Intensities per natural log unit. Continuum comparison values")
    print(f"CLE4 {1/math.pi**2:.7f}    CLE6 {1/(2*math.pi*math.sqrt(3)):.7f}")
    print("  W   n   r   loops    intensity     SE     length    D_eff       SE")
    loops(192, 80)
    loops(288, 64)
    if not args.first_two:
        loops(384, 48)
    circuits()
