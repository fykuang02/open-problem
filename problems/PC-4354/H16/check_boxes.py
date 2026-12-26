"""Check the archived records. Optionally regenerate them with Bai's compiled worker."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
REPORT = ROOT / 'box_records.txt'
SELF = 'SELFTEST OK 3fd5555555555555 3fd5555555555556 3f6ffffffffffc80 0000000000000000'
ROW = re.compile(r'BOX (0|[1-9][0-9]*) OK ([0-9a-f]{16}) ([0-9a-f]{16}) ([0-9a-f]{16}) '
                 r'(0|[1-9][0-9]*) (0|[1-9][0-9]*) (0|[1-9][0-9]*) ([0-3])')


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def value(field):
    """Nonnegative finite binary64, decoded as an exact dyadic rational."""
    x = int(field, 16)
    exp, mant = divmod(x, 2**52)
    require(0 <= exp < 2047, ('nonfinite or negative', field))
    if exp:
        mant += 2**52
    return mant*Fraction(2)**(max(exp, 1)-1075)


def check(lines):
    margins, errors, ratios = [], [], []
    n0 = pcg = split = r6 = 0
    require(len(lines) == 2799, 'row count')
    for i, line in enumerate(lines):
        m = ROW.fullmatch(line)
        require(m and int(m[1]) == i, ('missing, duplicated or malformed row', i))
        a, b, c = map(value, m.group(2, 3, 4))
        require(a > 0 and b >= 0 and c > 0, ('failed sign test', i))
        h, j, k, flag = map(int, m.group(5, 6, 7, 8))
        require((flag & 2) == 0 or i % 2 == 1, ('wrong sector', i))
        margins.append(a)
        errors.append(b)
        ratios.append(c)
        split += flag & 1
        r6 += flag >> 1
        n0 = max(n0, h)
        pcg += k
    i = margins.index(min(margins))
    print('PASS 2799 rows in ID order, 1400 Q1 and 1399 Q0')
    print('min margin', min(margins), 'at ID', i)
    print('max error', max(errors), 'min Barta ratio', min(ratios))
    print('split', split, 'r6', r6, 'max n0', n0, 'total PCG iterations', pcg)
    print('SHA-256 of rows with LF endings', sha256(('\n'.join(lines)+'\n').encode('ascii')).hexdigest())


def replay(upstream, worker, jobs):
    """Optional live run. Use trusted sources and compile the worker separately."""
    base, exe = Path(upstream).resolve(), Path(worker).resolve()
    require(1 <= jobs <= 18, 'jobs')
    hashes = re.findall(r'^([0-9a-f]{64})  (\S+)$', (ROOT/'RESEARCH.md').read_text(encoding='utf-8'), re.M)
    require(len(hashes) == 6, 'source hashes')
    for digest, name in hashes:
        require(sha256((base/name).read_bytes()).hexdigest() == digest, ('input changed', name))
    import flint
    sys.path.insert(0, str(base))
    import verify as v
    require(Path(v.__file__).resolve() == base/'verify.py', 'verify import')
    v.ctx.prec = 192
    v.ctx.threads = 1
    g = v.build_geometry()
    info = v.verify_analytic(v.load_strict_json(str(base/'certificate.json')), g)
    header, q0, q1, count = v.build_box_inputs(g, info)
    require((len(q0), len(q1), count) == (1399, 1400, 2799), 'sector sizes')
    for sector, rows in enumerate((q0, q1)):
        for row in rows:
            i, q = map(int, row.split()[:2])
            require(q == sector == 1-i%2, 'sector ID')
    st = subprocess.run([exe, '--selftest'], capture_output=True, check=True)
    require(not st.stderr and st.stdout.decode('ascii').splitlines() == [SELF], 'worker selftest')
    print(SELF, flush=True)
    def run(shard):
        data = (header(len(shard))+''.join(shard)).encode('ascii')
        proc = subprocess.run([exe], input=data, capture_output=True, check=True)
        require(not proc.stderr, 'worker diagnostic')
        out = proc.stdout.decode('ascii').splitlines()
        require(len(out) == len(shard), 'shard length')
        for row, line in zip(shard, out):
            m = ROW.fullmatch(line)
            require(m and m[1] == row.split()[0], 'unexpected worker output')
        return out
    shards = [q0[i::12] for i in range(12)] + [q1[i::6] for i in range(6)]
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        lines = [line for part in executor.map(run, shards) for line in part]
    lines.sort(key=lambda row: int(row.split()[1]))
    check(lines)
    print('Rows equal to archived records:', lines == REPORT.read_text(encoding='ascii').splitlines())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rerun', nargs=2, metavar=('UPSTREAM', 'COMPILED_WORKER'))
    parser.add_argument('--jobs', type=int, default=2)
    args = parser.parse_args()
    if args.rerun:
        replay(*args.rerun, args.jobs)
    else:
        check(REPORT.read_text(encoding='ascii').splitlines())
