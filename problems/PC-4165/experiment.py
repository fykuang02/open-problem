"""Independent stationary cylinders. No fitting, no thinning, no burn-in."""
import argparse
import csv
import math
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from honeycomb import sample, closed_loops


def one(width, replicate, seed):
    gen = np.random.default_rng([seed, width, replicate])
    height = 8 * width
    choices = sample(width, height, gen)
    loops = closed_loops(choices)
    flat = loops[loops[:, 1] == 0]
    side = np.maximum(flat[:, 2], flat[:, 3])
    for lower in [2, 4, 8, 16, 32, 64]:
        if lower * 4 > width:
            break
        upper = lower * 2
        usable = height - math.ceil(upper * 2 / math.sqrt(3.0)) - 3
        good = (side >= lower) & (side < upper) & (flat[:, 5] < usable)
        group = flat[good]
        yield [width, replicate, lower, usable, len(group), int(group[:, 0].sum()),
               int(group[:, 4].sum()), int(np.sum(choices == 1))]


def run():
    p = argparse.ArgumentParser()
    p.add_argument("--seed", type=int, default=416522)
    p.add_argument("--width", type=int, required=True)
    p.add_argument("--trials", type=int, required=True)
    p.add_argument("--output", required=True)
    args = p.parse_args()
    with open(args.output, "x", newline="", encoding="ascii") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["width", "replicate", "lower", "usable", "count",
                         "length", "area", "left_steps"])
        for i in range(args.trials):
            writer.writerows(one(args.width, i, args.seed))
            handle.flush()
            if (i + 1) % 16 == 0:
                print("width", args.width, "completed", i + 1, flush=True)


if __name__ == "__main__":
    run()
