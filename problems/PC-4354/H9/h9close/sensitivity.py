"""Worst-case chain deletion for the 12 H9 unmixed Uniform and Release endpoints.

Reads only the archived per-chain data. Uses integer arithmetic after extracting
the already rounded binary64 values. No sampler imports. Python 3.11+.
"""
from ast import literal_eval
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from struct import unpack
from zipfile import ZipFile


DATA = Path(__file__).resolve().parents[1] / "h9vmc" / "results" / "checkpoints.npz"
DIGEST = "401492522b6307758283be04cfe89ad6e5343d6f3de0fda3f001049999ede3d0"
N, COLS, SCALE = 16, 11, 1 << 53
NAMES = {"S": "Stripe", "C": "Coex", "D": "dBCS"}
PAIRS = ("SD", "CD", "CS")
ARMS = ("Uniform", "Release")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def chain_units(z, key):
    """First column as integer multiples of 2^-53, with exact sign."""
    raw = z.read(key + ".npy")
    require(raw[:8] == b"\x93NUMPY\x01\x00", "NPY format")
    start = 10 + int.from_bytes(raw[8:10], "little")
    header = literal_eval(raw[10:start].decode("ascii").strip())
    require(header == {"descr": "<f8", "fortran_order": False,
                       "shape": (N, COLS)}, "array layout")
    bits = unpack("<" + str(N * COLS) + "Q", raw[start:])[::COLS]
    # The high 12 bits are the sign bit 1 and biased exponent 1022.
    require(all(v >> 52 == 0xBFE for v in bits), "energy outside (-1,-1/2]")
    return [-((1 << 52) + v % (1 << 52)) for v in bits]


def extrema(x):
    """Min and max sum for each exact retained size by sorting and enumeration."""
    order = sorted(range(N), key=x.__getitem__)
    a = [x[i] for i in order]
    bounds = [(sum(a[:m]), sum(a[-m:])) for m in range(1, N + 1)]
    lo, hi = [None] * N, [None] * N
    count = 0
    for mask in range(1, 1 << N):
        j = mask.bit_count() - 1
        s = sum(v for i, v in enumerate(x) if mask >> i & 1)
        count += 1
        if lo[j] is None or s < lo[j]:
            lo[j] = s
        if hi[j] is None or s > hi[j]:
            hi[j] = s
    require(bounds == list(zip(lo, hi)), "subset check")
    for m in range(1, N):
        require(bounds[m-1][0] * (m+1) <= bounds[m][0] * m and
                bounds[m-1][1] * (m+1) >= bounds[m][1] * m, "nested means")
    return order, bounds, count


def display(num, den, upper):
    scaled = num * 10**9
    q = -((-scaled) // den) if upper else scaled // den
    return ("-" if q < 0 else "") + f"{abs(q)//10**6}.{abs(q)%10**6:06d}"


def report():
    raw = DATA.read_bytes()
    require(sha256(raw).hexdigest() == DIGEST, "pinned input digest")
    print("checkpoints.npz SHA-256", DIGEST)
    print("Exact units per site, divide both signed integer numerators by denominator.")
    print("All retained sizes >= m = 16-k are allowed independently per endpoint.")
    print("run arm gap k m lower_num upper_num denominator strict_sign_preserved")
    sets, caps, first_loss, intervals = 0, {}, [], {}
    with ZipFile(BytesIO(raw)) as z:
        for run in range(2):
            for arm in ARMS:
                orders, bounds = {}, {}
                for b, name in NAMES.items():
                    key = f"pure{run}__{arm}_{name}"
                    values = chain_units(z, key)
                    orders[b], bounds[b], tested = extrema(values)
                    sets += tested
                for ab in PAIRS:
                    a, b = ab
                    # Uniform D < C < S, Release S < C < D.
                    sign = (1 if ab in ("SD", "CD") else -1) * (1 if arm == "Uniform" else -1)
                    cap = -1
                    for k in range(N):
                        m = N - k
                        al, ah = bounds[a][m - 1]
                        bl, bh = bounds[b][m - 1]
                        low, high = al - bh, ah - bl
                        ok = low > 0 if sign > 0 else high < 0
                        print(run, arm, a + "-" + b, k, m, low, high, m * SCALE, int(ok))
                        intervals[run, arm, ab, k] = (display(low, m * SCALE, False),
                                                     display(high, m * SCALE, True))
                        if ok:
                            require(cap == k - 1, "nonmonotone sign preservation")
                            cap = k
                        elif k == cap + 1:
                            ia = orders[a][:m] if sign > 0 else orders[a][-m:]
                            ib = orders[b][-m:] if sign > 0 else orders[b][:m]
                            first_loss.append((run, arm, a + "-" + b, k, sorted(ia), sorted(ib)))
                    require(cap >= 0, "original sign")
                    caps[run, arm, ab] = cap
    print("Nonempty retained subsets enumerated", sets)
    print("Max k per endpoint for strict signs")
    print("run gap Uniform Release reversal")
    for run in range(2):
        for ab in PAIRS:
            pair = [caps[run, arm, ab] for arm in ARMS]
            print(run, "-".join(ab), *pair, min(pair))
        print("all three reversals in run", run, min(c for (r, _, _), c in caps.items() if run == r))
    print("both complete rankings in both runs", min(caps.values()))
    print("Outward enclosures in thousandths of t per site")
    print("run arm gap k lower upper")
    for (run, arm, ab), c in caps.items():
        for k in sorted({min(caps.values()), c, min(c + 1, N - 1)}):
            print(run, arm, "-".join(ab), k, *intervals[run, arm, ab, k])
    print("First loss witnesses, zero-based retained rows in first and second endpoint")
    for item in first_loss:
        print(*item)


if __name__ == "__main__":
    report()
