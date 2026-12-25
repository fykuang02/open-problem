"""Verify the graph, square and transfer certificates. See proof.md."""

from pathlib import Path
import json, sys
from sectors import NUM, DEN, tabulate, REPS, ALL, need
from squares import detailed, patterns4, vertex_rows, ISO
from direct import run, F, S, DEN as RATE_DEN

ROOT = Path(__file__).resolve().parent
TARGET = 4685277000
R = F(15427, 10000)


def local(q, t):
    need(all(type(v) is int and abs(v) <= S // 20 for v in q.values()), "charge size")
    need(q["hZ"] == 0 and len(ISO) == 48, "missing triple")
    slack = [[], [], [], []]
    for h, x, y, kind, flow in detailed():
        cost = q[x] + q[y] + sum(q[k] * v for k, v in flow)
        if kind:
            cost += q["h" + kind]
        slack[int(kind is None)].append(t[h] - cost)
    for terms in patterns4():
        slack[2].append(sum(q[x] for x in terms))
    for charges, a, b in vertex_rows():
        slack[3].append(2 * (sum(q[k] for k in charges) - q["gamma"]) + q[a] + q[b])
    counts = list(map(len, slack))
    margins = list(map(min, slack))
    need(counts == [6400, 6400, 15, 2430] and min(margins) >= 0, "local inequalities")
    return counts, margins


def main():
    q = json.loads((ROOT / "witness.json").read_text())
    stored = json.loads((ROOT / "costs.json").read_text())
    need(len(REPS) == 150 and len(stored) == len(ALL) == 1024, "pattern count")
    need(all(type(x) is int for x in stored), "cost integer type")
    if "--partial" not in sys.argv:
        fresh = tabulate(verbose=False)
        need([fresh[h] for h in ALL] == stored, "certified cost mismatch")
        print(
            "PASS. Recomputed 150 classes / 1024 patterns, range",
            min(stored),
            max(stored),
            flush=True,
        )
    else:
        print("PARTIAL RUN. Using stored costs. Omitting panel recomputation.")
    table = dict(zip(ALL, stored))
    print("local counts, minimum slacks", *local(q, table), flush=True)
    for key in ["gamma", "q00", "hS"]:
        bad = q.copy()
        bad[key] += (-1 if key == "q00" else 1) * 10**10
        try:
            local(bad, table)
        except ArithmeticError:
            print("rejected altered", key)
        else:
            raise ArithmeticError("bad negative control")
    run(q, TARGET)
    u = (R - 1) / (R + 1)
    rate = F(TARGET, RATE_DEN)
    need(u >= F(NUM, DEN) and u * rate < 1, "geometric summability")
    print("PASS. rate <=", rate, "strict gap", 1 - u * rate, ", exp(2 K_c) >", R)


if __name__ == "__main__":
    main()
