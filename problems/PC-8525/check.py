"""Integer hit kernels, ordered deletion and leaf summation on a finite test case."""
from itertools import product

def kernel(sets):
    return [[len(a & b) for b in sets] for a in sets]

# After grid 0 removes trace 0, trace 1 loses its partner on grid 1.
grids = [[{0}, {1}, {1}, {1}], [{0}, {0}, {1}, {1}]]
mat = list(map(kernel, grids))
S = set(range(4))
stages = []
while True:
    drops = {}
    for i in S:
        for a, M in enumerate(mat):
            if sum(M[i][j] for j in S) < 2:
                drops[i] = a
                break
    if not drops:
        break
    stages.append((S.copy(), drops))
    S -= drops.keys()
assert len(stages) == 2 and S == {2, 3}
for a, M in enumerate(mat):
    E = {i for _, drops in stages for i, t in drops.items() if t == a}
    energy = sum(M[i][j] for i in E for j in E)
    charge = sum(M[i][j] for F, drops in stages for i,t in drops.items() if a==t for j in F)
    assert energy <= 2*charge <= 2*len(E)*2
    print(f"grid {a}, energy {energy}, ordered charge {charge}")
A, B = mat
total = sum(A[i][j]*B[j][k]*B[j][l] for i,j,k,l in product(range(4), repeat=4))
assert total == sum(sum(A[j])*sum(B[j])**2 for j in range(4))
print("retained", sorted(S), "tree sum", total)
