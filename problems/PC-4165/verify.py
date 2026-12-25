"""Independent exhaustive small-state tests. Python 3.10+, same packages as sample."""
import itertools
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from honeycomb import modes, transition, closed_loops


def verify_kernel(W):
    V = modes(W)
    n = V.shape[1]
    states = list(itertools.combinations(range(W), n))
    ix = {x: i for i, x in enumerate(states)}
    h = np.array([np.linalg.det(V[list(x)]) for x in states])
    if h[0] < 0:
        h = -h
    assert min(h) > 0 and abs(h @ h - 1) < 5e-13
    root = np.prod(2*np.cos(np.arange(1, n, 2)*np.pi / (2*W)))**2
    T = np.zeros((len(states), len(states)))
    P = np.zeros_like(T)
    max_error = 0.
    for i, x in enumerate(states):
        Q = transition(V, np.array(x))
        for jumps in itertools.product((0, 1), repeat=n):
            y = tuple(sorted((a + b) % W for a, b in zip(x, jumps)))
            B = np.where(np.array(jumps)[:, None], Q, np.eye(n) - Q)
            determinant = np.linalg.det(B)
            if y not in ix:
                assert abs(determinant) < 1.e-12
                continue
            j = ix[y]
            T[i, j] += 1
            correct = h[j] / (root * h[i])
            pivot = 1.0
            A = Q.copy()
            for step in jumps:
                p = A[0, 0]
                pivot *= p if step else 1 - p
                A = A[1:, 1:] - np.outer(A[1:, 0], A[0, 1:]) / (p if step else p - 1)
            max_error = max(max_error, abs(pivot-correct), abs(determinant-correct))
            P[i, j] = pivot
    stat = h**2
    assert T.max() == 1 and max_error < 1.e-12
    assert np.max(abs(P.sum(axis=1) - 1)) < 1.e-12
    assert np.max(abs(stat @ P - stat)) < 1.e-12
    assert np.max(abs(T @ h - root*h)) < 1.e-11
    print(f"W={W:2d} states={len(states):3d} choices={len(states)*2**n:5d} "
          f"legal={int(T.sum()):4d}  conditional and stationary errors < 1e-12")


def verify_loops():
    # If every black vertex matches in the same cell, successive layers
    # consist of one horizontal winding contour each.
    W, H = 12, 11
    result = closed_loops(np.zeros((H, W), dtype=np.int8))
    assert len(result) == H-1 and np.all(np.abs(result[:, 1]) == 1)
    assert np.all(result[:, 0] == 2*W)
    # Freeze every third face into a six-cycle, using disjoint cells.
    # A face uses black (x,t), (x+1,t), (x,t-1) and white
    # (x+1,t+1), (x+1,t), (x,t) in a suitable orientation.
    # Instead of picking a particular orientation, exhaust all linear
    # period-three color rules and require a disjoint hexagon cover.
    found = 0
    for s in (1, 2):
        for perm in itertools.permutations(range(3)):
            x = np.arange(W)[None, :]
            t = np.arange(H)[:, None]
            table = np.array(perm, dtype=np.int8)[(x + s*t) % 3]
            check = ((table[1:] == 0).astype(int)
                     + (table[:-1] == 1) + np.roll(table[:-1] == 2, 1, axis=1))
            if not np.all(check == 1):
                continue
            loops = closed_loops(table)
            if len(loops) == W*(H-2)//3 and np.all(loops[:, 0] == 6):
                assert np.all(loops[:, 1] == 0) and np.all(loops[:, 4] == 1)
                assert np.allclose(loops[:, 2], 1.0)
                assert np.allclose(loops[:, 3], 2/np.sqrt(3.0))
                found += 1
    assert found == 3
    print("Winding and contractible hexagon tests passed.")


if __name__ == "__main__":
    verify_kernel(6)
    verify_kernel(9)
    verify_loops()
