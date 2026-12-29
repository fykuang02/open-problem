"""Exact small-torus checks for the smoothing and reciprocal identities."""
from fractions import Fraction as Q
from pathlib import Path
import runpy


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


lib = runpy.run_path(str(Path(__file__).resolve().parents[1]/"width-comparison"/"check_spatial.py"))
X, shift, neg, N = (lib[k] for k in ('X', 'shift', 'neg', 'N'))


def check():
    s, p, H, _, _ = lib['torus']()
    A, P, _, _ = lib['displacement'](s, p, H)
    # Besides the Ising offset row use a different law with a directional bias.
    # Only the algebraic detailed-balance identity is tested with this law.
    for law in (p, [Q(2*(i+1), N*(N+1)) for i in range(N)]):
        for x in X:
            row = P[x]
            smooth = [Q(0)]*N
            collision = ret = 0
            for y in X:
                for i, pi in enumerate(law):
                    for j, pj in enumerate(law):
                        w = shift[shift[y][i]][neg[j]]
                        mass = row[y]*pi*pj
                        smooth[w] += mass
                        if w:
                            collision += mass*row[w]
                            ret += mass*P[w][x]
            require(sum(smooth) == 1 and smooth[0] > 0, 'lost mass')
            u = [sum(law[v]*law[shift[v][k]] for v in range(N)) for k in range(N)]
            h = [sum(row[v]*u[shift[neg[v]][k]] for v in X) for k in range(N)]
            require(h == smooth, 'convolution')
            weighted = sum(row[w]*h[w]/A[w] for w in X)
            require(collision == sum(row[w]*h[w] for w in X) > 0, 'collision')
            require(ret == A[x]*weighted and weighted > collision, 'return')
            require(all(row[w]/P[w][x] == A[w]/A[x] for w in X), 'reciprocal')
    print('Short (9)-(11): 11 starts x 2 offset laws, 121 reciprocal identities')


if __name__ == '__main__':
    check()
