"""Connect the stored binary64 orbital arrays to their exact dyadic freezes."""
from ast import literal_eval
from hashlib import sha256
from pathlib import Path
from sys import argv
from zipfile import ZipFile
import re
from struct import unpack
from exact import N, B, M, MULT, STARTS, SRC, V, F, dot, read, check, gram_test

SCALE = 1 << 53
DEN = SCALE*SCALE


def checkpoint(path):
    raw = path.read_bytes()
    check(raw[:8] == b"\x93NUMPY\x01\x00", "npy")
    start = 10 + int.from_bytes(raw[8:10], "little")
    head = literal_eval(raw[10:start].decode("ascii"))
    check(head == dict(descr="<f8", fortran_order=False, shape=(B,2*N,N)), "dtype")
    ratios = [t.as_integer_ratio() for t in unpack(f"<{B*2*N*N}d",raw[start:])]
    scale = max(SCALE,max(b for a,b in ratios))
    it = iter(a*(scale//b) for a,b in ratios)
    blocks = [[[next(it) for _ in range(N)] for _ in range(2*N)] for _ in range(B)]
    print("checkpoint",path.name,sha256(raw).hexdigest(),flush=True)
    return blocks, scale


def proj_error(w,q,scale):
    """Squared Frobenius distances of WW^T-QQ^T, W^TW-I and Q^TQ-I."""
    y = [[v*(scale//SCALE) for v in row] for row in q]
    diff = sum((dot(a,b)-dot(u,v))**2 for a,u in zip(w,y) for b,v in zip(w,y))
    def defect(mat):
        cols = list(zip(*mat))
        return sum((dot(a,b)-(i==j)*scale**2)**2
                   for i,a in enumerate(cols) for j,b in enumerate(cols))
    return diff,defect(w),defect(y)


def norm_check(name,mats):
    """Full integer product of linear factors, truncating at the desired count."""
    poly = [1]+[0]*M
    err = 0
    for q in mats:
        j,a,b = gram_test(q)
        if name == "both60":
            check(all(5*max(a[i][i],b[i][i]) >= 3*DEN for i in range(N)), "gap")
            err += sum(a[u][v]**2+b[u][v]**2
                       for u in j for v in range(N) if v not in j)
        for i in range(N):
            pa,pb = a[i][i],b[i][i]
            poly = [pb*x+pa*y for x,y in zip(poly,[0]+poly[:-1])]
    check(err*10**26 < DEN**2, "cross sector overlap")
    check(poly[M]*20 > DEN**V, "diagonal projected weight")
    return poly[M]*10**8//DEN**V


def endpoints(path):
    raw = path.read_bytes()
    log = raw.decode("utf-16" if raw.startswith(b"\xff\xfe") else "utf-8")
    check(log.strip().endswith("All independent full-Gram checks passed."), "incomplete exact run")
    for i in (12,15,16,60):
        for tag in STARTS:
            name = f"{tag}{i}.npz"
            with ZipFile(SRC/name) as inp:
                digest = sha256(inp.read("q.npy")).hexdigest()
            check(f"input {name} {digest}" in log.splitlines(), "exact input mismatch")
    row = r"^(\w+) in \[(-?\d+),(-?\d+)\) \* 10\^-24\s*$"
    boxes = {}
    for name,a,b in re.findall(row,log,re.M):
        check(name not in boxes and int(b)==int(a)+1, "box")
        boxes[name] = (F(int(a),10**24), F(int(b),10**24))
    return boxes


def transfer(boxes):
    tiny = F(8,10**11)
    for i in (12,15,16,60):
        a,b = boxes[f"gap{i}"]
        check((a if i<16 else -b)-2*tiny > F(58,10**6), "raw gap")
        sl,su = boxes[f"stripe{i}"]
        cl,cu = boxes[f"both{i}"]
        dl,du = boxes[f"d{i}"]
        check(dl-max(su,cu)-2*tiny > F(49,100), "raw paired")
    delta = F(5,10**12)
    check(boxes["probability"][0]-2*delta>F(97,100), "selected weight")
    check(2/(F(94,100)-2*delta) < 3, "leading projectors")
    check(2*7*7*delta+tiny < F(6,10**10), "raw phase transfer")
    tol = F(6,10**10)
    a,b = boxes["gap60"]
    d,e = boxes["slope"]
    check(a+d-tol>F(527,10**6), "raw dephased")
    check(b+e*F(504703,10**6)+tol < 0, "raw crossing left")
    check(a+d*F(504706,10**6)-tol > 0, "raw crossing right")
    print("All inequalities transferred. Raw phase crossing in (0.504703,0.504706).")


def verify():
    for t in (12,15,16,60):
        for tag in STARTS:
            name = f"{tag}{t}"
            modes = read(SRC/f"{name}.npz")
            mats = [q for q,n in zip(modes,MULT) for _ in range(n)]
            w,scale = checkpoint(SRC.parent/"main"/f"{name}.npy")
            norms = [sum(row) for row in zip(*(proj_error(x,y,scale)
                                                for x,y in zip(w,mats)))]
            check(max(norms)*10**26 < scale**4, "Frobenius distance")
            floor = norm_check(name,mats)
            sq = [n*10**32//scale**4 for n in norms]
            print(name,"floor of squares * 1e32",*sq,
                  "floor of diagonal weight * 1e8",floor,flush=True)
    eps = F(1,2**45)
    check((F(1,20)-V*eps*(1+eps)**(V-1))/(1+eps)**V > F(1,25),"projection")
    check(F(2)/((F(3,5)-eps)*(1-eps)) < 4,"correction")
    check(4*7*5*F(5,10**13) < F(8,10**11),"energy")
    print("All 12 saved checkpoint energies within 8e-11 of frozen candidates.")


if __name__ == "__main__":
    verify()
    if len(argv) == 2:
        transfer(endpoints(Path(argv[1])))
