"""Integer checks for the real spin-number-preserving gate proposals."""
from pathlib import Path
import numpy as np


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def labels():
    digits = np.indices((4,)*4).reshape(4,256)
    return (8*(digits % 2) + digits//2).sum(0)


def load():
    keys = labels()
    sectors = [np.flatnonzero(keys == k) for k in np.unique(keys)]
    lines = Path(__file__).with_name("gates.txt").read_text(encoding="ascii").splitlines()
    require(len(lines) == 4*256, "gate rows")
    scale = 2**46
    gates = np.zeros((4,256,256))
    for g,gate in enumerate(gates):
        err = 0
        near = 0
        for ix in sectors:
            rows = [list(map(int, lines[256*g+i].split())) for i in ix]
            n = len(ix)
            require(all(len(row)==n and all(abs(t)<=2*scale for t in row)
                        for row in rows), "gate coefficients")
            for i in range(n):
                row_error, move = 0, 0
                for j in range(n):
                    defect = sum(row[i]*row[j] for row in rows)-(i==j)*scale**2
                    row_error += abs(defect)
                    move += abs(defect+2*(i==j)*scale**2-scale*(rows[i][j]+rows[j][i]))
                err = max(err,row_error)
                near = max(near,move)
            gate[np.ix_(ix,ix)] = np.array(rows,dtype=np.float64)/scale
        require(err*10**10 < scale**2, "Gram defect")
        if g >= 2:
            require(near*10000 < 196*scale**2, "distance from identity")
        print(f"gate {g} integer Gram and displacement row sums / 2^92: {err} {near}")
    return gates[:2],gates[2:]


if __name__ == "__main__":
    load()
