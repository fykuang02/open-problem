"""Optional full verification from hash-pinned upstream inputs. Python 3.10+."""

import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
from urllib.request import urlopen

from upper import HERE, ORIGINAL, SCALE, ZERO, aggregate, move, verify
from local import ORIGINAL_WORDS
from spectrum import check

BASE = "https://raw.githubusercontent.com/"
HUANG = (
    BASE
    + "xiaohuang-6/pc-141-ym-c11-su3-bounds/312162385efa7f9f337e27e7de6cce28bd2948d7/"
)
ALRAMADAN = (
    BASE
    + "mamdouh-xtam/ym-c11-su3-plaquette/17ac7558854fb8fbd61c36cf435790361843bd3f/submission/cert/"
)
DATA = "c2_orth_nocuts_hi.json.gz"
PINS = {
    DATA: "94d560ded591cd0d9828a4be9e931d37bd4797469c54dab9274bad3285ff743e",
    "gibbs1_vars.py": "aa5a60099725b82d0c0be876209a8e21024500595e6097370130aea18f65a92c",
    "verify_eq_recipe.py": "91a5b522d2bdd664d59881965807281adb131c99fede3f12343273f85d3dd187",
    "verify_gram_exact.cpp": "8c59719b5d36ee1dc7c48938af255959098698c3375158a8c058d52e585ec47b",
    "verify_su3_cert.py": "0b22906fa3790c1b0bbf5a4bef90f25adecf339a7fd41dcd551fcca537a13fbe",
    "verify_su3_lib.py": "9012d81df1e46c46e590fea1e2a277506207e78f1122b24b422d9dad669a3de6",
    "replay.py": "b787d18d29da152d5c7be34b21943e8bd25b426c081a2bc500c0f9971c26f533",
}


def sources(folder, fetch):
    for name, digest in PINS.items():
        p = folder / name
        if fetch and not p.exists():
            url = (
                ALRAMADAN
                if name == "replay.py"
                else HUANG + ("data/" if name == DATA else "")
            ) + name
            with urlopen(url, timeout=120) as r:
                data = r.read()
            assert hashlib.sha256(data).hexdigest() == digest, name
            with p.open("xb") as f:
                f.write(data)
        assert hashlib.sha256(p.read_bytes()).hexdigest() == digest, name


def points(word, start=ZERO):
    pos = start
    pts = [pos]
    for ch in word:
        d = int(ch)
        assert 0 <= d < 8
        pos = move(pos, d % 4, 1 if d < 4 else -1)
        pts.append(pos)
    return pts


def geometry(cert):
    # The upstream verifier checks the half-spaces. Additionally check the two
    # endpoints, closure, charges, and the absence of periodic coincidences in SD.
    for b in cert["blocks"]:
        open_path = b["ops"][0]["is_open"]
        assert (b["charge"], b["den"]) in ([(0, 1)] if open_path else [(1, 2), (-1, 2)])
        endpoints = set()
        for op in b["ops"]:
            assert op["is_open"] == open_path
            if open_path:
                s = tuple(op["start"])
                endpoints.add((s, points(op["path"], s)[-1]))
            else:
                assert not op["path"]
            for word, x in op["loops"]:
                assert points(word, tuple(x))[-1] == tuple(x)
        assert len(endpoints) <= 1
    spans = {}
    for e in cert["eqs"]:
        kind, meta = e["kind"], e["meta"]
        if not kind.startswith("sd"):
            continue
        w, *pieces = meta.split(":")
        if kind == "sd1":
            paths = [(w, ZERO)]
        elif kind == "sd_bt":
            i, d = map(int, pieces[-2:])
            w = w[i:] + w[:i]
            if len(pieces) == 3:
                t = int(pieces[0][1:])
                w = str(t) + w + str(t ^ 4)
            paths = [(str(d) + str(d ^ 4) + w, ZERO)]
        else:
            assert kind == "sd2r"
            paths = [
                (p, tuple(map(int, x.split(","))))
                for p, x in (pair.split("@") for pair in w.split("|"))
            ]
        vertices = []
        for p, x in paths:
            pts = points(p, x)
            assert pts[-1] == x
            vertices.extend(pts)
        spans[kind] = max(
            spans.get(kind, 0), max(max(r) - min(r) for r in zip(*vertices))
        )
    print("SD spans:", spans)
    assert max(spans.values()) < 7


def check_words(v):
    # Use the pinned canonicalizer on unreduced plaquettes around one edge.
    p = (0, 1, 4, 5)
    q = (0, 2, 4, 6)
    s = (0, 5, 4, 1)

    def key(*paths):
        return v.canon_multi_exact([(w, ZERO) for w in paths])

    assert list(ORIGINAL_WORDS) == [
        key(p),
        key(p + v.rev_path(q)),
        key(p + v.rev_path(s)),
        key(p, v.rev_path(q)),
        key(p, q),
        key(p, v.rev_path(s)),
        key(p, s),
        key(p, v.rev_path(p)),
        key(p + p),
        v.canon_multi_exact(
            [(p, ZERO), (v.rev_path(p), ZERO), ((2, 2, 3, 6, 6, 7), (0, 0, -1, -1))]
        ),
    ]


def rebuild(folder, binary, cached=None):
    sys.path.insert(0, str(folder))
    import verify_su3_cert as v

    check_words(v)
    z = v._load_json(str(folder / DATA))
    keys = z["vars"]
    assert len(keys) == len(set(keys)) == 125063 and len(z["sides"]) == 1
    side = z["sides"][0]
    assert side["side"] == "upper" and not side["cuts"]
    assert len(z["blocks"]) == len(side["gram"]) == 15
    assert 2 * int(side["W_den"]) * int(side["V_den"]) ** 2 == SCALE
    for g in side["gram"]:
        assert len(g["vectors"]) == len(g["weights"])
        for vec in g["vectors"]:
            assert len({i for i, _ in vec}) == len(vec)
    geometry(z)
    gram = {}
    original = v._run_gram_cpp

    def capture(*args):
        if cached is None:
            gram.update(original(*args))
        else:
            # Development check only. Full replay always recomputes this file.
            assert (
                hashlib.sha256(Path(cached).read_bytes()).hexdigest()
                == "92db13d1f188bdc50edeba98b76bef6272efd9f5079bee7e6cf4610320acc9ea"
            )
            for line in Path(cached).read_text("ascii").splitlines():
                i, n = map(int, line.split())
                assert i not in gram and 0 <= i < len(keys)
                gram[i] = n
        return gram

    v._run_gram_cpp = capture
    result = v.verify_certificate(z, gram_bin=str(binary))
    assert result == {"L0": 8, "bounds": {"upper": ORIGINAL}}
    assert gram and len(z["eqs"]) == len(side["eq_nums"]) == 2607
    r = [gram.get(k, 0) for k in range(len(keys))]
    r[1] += SCALE
    scale, rem = divmod(SCALE, int(side["M_den"]))
    assert rem == 0
    recipes = {e["id"]: e["terms"] for e in z["eqs"]}
    for eid, num in side["eq_nums"]:
        for i, a in recipes[eid]:
            r[i] += scale * int(num) * int(a)
    print("Verified original, recomputing residual groups.", flush=True)
    data = aggregate(keys, r)
    verify(data)
    return data


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument(
        "--fetch", action="store_true", help="fetch and hash only, no execution"
    )
    p.add_argument("--binary", type=Path, help="compiled pinned C++ Gram verifier")
    args = p.parse_args()
    folder = args.folder.resolve()
    if args.fetch:
        folder.mkdir(parents=True, exist_ok=True)
        sources(folder, True)
        print("Pinned inputs verified. Review and compile before running.")
    else:
        if not args.binary:
            p.error("provide --binary or --fetch")
        sources(folder, False)
        check()
        subprocess.run([sys.executable, "-B", str(HERE / "geometry.py")], check=True)
        subprocess.run([sys.executable, "-B", str(HERE / "lower.py")], check=True)
        subprocess.run([sys.executable, "-I", str(folder / "replay.py")], check=True)
        data = rebuild(folder, args.binary.resolve())
        assert data == (HERE / "residual.txt").read_text("ascii")
        print("All aggregated numerators reproduced.")
