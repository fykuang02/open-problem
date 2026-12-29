"""Read four pinned PC-4354 #13477 files as data, without running third-party code."""
from hashlib import sha256
from http.client import IncompleteRead
from pathlib import Path
from urllib.error import URLError
from urllib.request import urlopen

import numpy as np


REVISION = "cf0d707770c469e03762e32733ad07208a0d444f"
ROOT = ("https://raw.githubusercontent.com/sultan11th/physics-commons-research/"
        + REVISION + "/pc-4354-h10/runs/")
FILES = {
    "passA": (6926, "03c2dc3bf4d3d01bb2f4bcead1ebad1cd27919a85538a9594ca421c92b44d354"),
    "passB": (6926, "03964eb77984f03ee5accac3ed17fbb45b9efccbcd6c0a714bfc760a549dc113"),
    "diag": (0, "74be05d42a9c34a2459a1347a9be9aef019f6ae160ed42b99da74b0fa08e7cff"),
    "diag2": (1266, "2da1976a10db10940eb6ce1521a37af07d521806163aaf82ddeba6c0dcfb36af"),
}
STATES = ("bounded", "base", "linear")
N = 1266


def require(test, message):
    if not test:
        raise ValueError(message)


def _read(name, folder):
    key = name + ".txt"
    if folder is not None:
        data = (Path(folder)/key).read_bytes()
    else:
        for attempt in range(4):
            try:
                with urlopen(ROOT+key, timeout=40) as response:
                    data = response.read()
                break
            except (URLError, IncompleteRead, TimeoutError, ConnectionError):
                if attempt == 3:
                    raise
    require(sha256(data).hexdigest() == FILES[name][1], "Unexpected SHA-256 for "+key)
    return data.decode("ascii").splitlines()


def _parse(name, folder, *, lines=None):
    configs, energies, contacts, proposals = {}, {}, {}, []
    rows = iter(_read(name, folder) if lines is None else lines)
    for row in rows:
        tag, chain, digits = row.split()
        i = int(chain)
        require(tag == "C" and len(digits) == 128 and i not in configs, "configuration")
        configs[i] = bytes.fromhex(digits)
        header = next(rows).split()
        require(len(header) == 12 and header[:2] == ["X",chain], "header")
        energies[i] = float(header[3])  # already centered by Eref, not divided by 256
        contacts[i] = int(header[4])
        k = int(header[8])
        rule = 1 if name.startswith("diag") else (1,3,6,12,20)[
            sum(abs(energies[i]) >= v for v in (2,3,4,6))]
        require(k == rule, "number of drawn neighbors")
        for _ in range(k):
            q = next(rows).split()
            require(len(q) == 10 and q[:2] == ["N",chain], "draw")
            spin, src, dst = map(int,q[2:5])
            proposals.append((i,spin,src,dst,int(q[7])))
        require(next(rows).split()[:2] == ["E",chain], "unfinished record")
    ids = np.array(sorted(configs))
    offset = FILES[name][0]
    require(np.array_equal(ids,np.arange(offset,offset+N)), "chain list")
    buf = b"".join(configs[i] for i in ids)
    bits = np.unpackbits(np.frombuffer(buf,np.uint8),bitorder="big")
    occ = bits.reshape(N,2,16,16).astype(np.float64)
    e = np.array([energies[i] for i in ids])
    require(np.isfinite(e).all(), "energies")
    require((occ.sum(axis=(2,3)) == 112).all(), "spin counts")
    potential = 8*(occ[:,0]*occ[:,1]).sum(axis=(1,2))
    require(np.array_equal(potential,[contacts[i] for i in ids]), "potential energies")
    flat = occ.reshape(N,2,256)
    for i,spin,src,dst,v in proposals:
        x,y = divmod(src,16)
        r,s = divmod(dst,16)
        require(((x-r)%16,(y-s)%16) in {(1,0),(15,0),(0,1),(0,15)}, "adjacency")
        state = flat[i-offset]
        require(state[spin,src] == 1 and state[spin,dst] == 0, "hop endpoints")
        delta = 8*(state[1-spin,dst]-state[1-spin,src])
        require(potential[i-offset]+delta == v, "hopped potential")
    return ids,occ,e


def load_runs(folder=None):
    """Key -> (chain ids, occupations [chain, spin, x, y], centered total e)."""
    return {name: _parse(name, folder) for name in FILES}


def weights(e, state="bounded"):
    """Squared factors on sampled support. See the node caveat for 'linear'."""
    e = np.asarray(e,dtype=np.float64)
    if state == "bounded":
        return (1-.03*e/np.sqrt(1+(e/8)**2))**2
    if state == "base":
        return np.ones_like(e)
    if state == "linear":
        return (1-.04*e)**2
    raise ValueError(state)


if __name__ == "__main__":
    import sys
    for tag,(ids,occ,e) in load_runs(*sys.argv[1:]).items():
        print(tag,FILES[tag][1],ids[0],ids[-1],len(ids),occ.shape,e.mean()/256-.760115)
