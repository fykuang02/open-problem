"""Exhaustive local tests for the C2 proof. Standard library only."""
import itertools as it
import math
from collections import Counter, defaultdict
from functools import lru_cache

if not __debug__:
    raise SystemExit("Run without -O or -OO. Verification requires enabled assertions.")

n = 4
N = 3 * n * n
dirs = tuple(tuple(int(j == i) for j in range(3)) for i in range(3))
d = (1, 1, 1)
stats = Counter()
good_hits = Counter()
projected_hits = Counter()


def add(u, v, k=1):
    return tuple(a + k * b for a, b in zip(u, v))


def norm(u):
    x, y, z = u
    return x % n, y % n, x+y+z-x % n-y % n


def proj(u):
    x, y, z = u
    return (2*x-y-z) % (3*n), (2*y-x-z) % (3*n)


def plus(u, modifications):
    return (sum(u) < 0) != (norm(u) in modifications)


def bond(u, i):
    return norm(u), i


def faces(modifications):
    """Toggle incident faces of each changed cube on the sheared torus."""
    result = set(base)
    for u in modifications:
        for i, e in enumerate(dirs):
            result.symmetric_difference_update([bond(u, i), bond(add(u, e, -1), i)])
    return result


@lru_cache(None)
def geometry(f):
    """Dual face, all its edges and the two projected triangles."""
    u, i = f
    j, k = [e for r, e in enumerate(dirs) if r != i]
    a = add(u, dirs[i])
    b, c = add(a, j), add(a, k)
    v = add(b, k)
    # a and v are the two obtuse corners of the projected rhombus.
    tri = [frozenset(map(proj, corners)) for corners in [(a,b,v), (a,c,v)]]
    perimeter = {}
    for s, t in [(a,b),(a,c),(v,c),(v,b)]:
        perimeter[frozenset((proj(s),proj(t)))] = frozenset((norm(s),norm(t)))
    return tri, perimeter


def connected_and_projection(F, mods, count_collisions=False):
    cover = defaultdict(list)
    inc = defaultdict(list)
    for f in F:
        tri, rim = geometry(f)
        for t in tri:
            cover[t].append(f)
        for edge in rim.values():
            inc[edge].append(f)
    assert len(cover) == 2*N
    assert all(len(a) in [2, 4] for a in inc.values())
    rev = {f for f in F if not plus(f[0], mods)}
    assert len(F) == N + 2*len(rev)
    assert all(sum(1-2*(f in rev) for f in chain) == 1 for chain in cover.values())
    erased = {f for a in cover.values() if len(a)>1 for f in a}
    assert len(erased) <= 3*(len(F)-N)
    # Two retained tiles sharing a projected edge must meet in space.
    projected = defaultdict(list)
    for f in F-erased:
        for edge, actual in geometry(f)[1].items():
            projected[edge].append(actual)
    paid = 0
    for edge, actual in projected.items():
        if len(actual)==1:
            paid += 1
            continue
        assert len(actual)==2 and actual[0]==actual[1] and len(inc[actual[0]])==2
    assert paid <= 3*(2*N-2*len(F-erased))
    # Connectivity with the actual edge-incidence convention.
    seen = set()
    stack = [next(iter(F))]
    while stack:
        f = stack.pop()
        if f in seen:
            continue
        seen.add(f)
        for edge in geometry(f)[1].values():
            stack.extend(inc[edge])
    if seen == F:
        # Rooted physical and projected collision counts for section 6.
        # In this finite ensemble each modified sign set has unit weight.
        singular = {v for f in erased for t in geometry(f)[0] for v in t}
        regular_lifts = {}
        columns = defaultdict(list)
        for f in F:
            u, i = f
            if i == 2:
                columns[u[:2]].append(norm(add(u,dirs[2])))
            if f in erased:
                continue
            for edge in geometry(f)[1].values():
                for vertex in edge:
                    key = proj(vertex)
                    if key not in singular:
                        assert regular_lifts.setdefault(key,vertex) == vertex
        assert len(regular_lifts) + len(singular) == N
        if count_collisions:
            projected_hits.update(regular_lifts.values())
            for levels in columns.values():
                if len(levels) == 1 and proj(levels[0]) not in singular:
                    assert regular_lifts[proj(levels[0])] == levels[0]
                    good_hits.update(levels)
    return seen == F


@lru_cache(None)
def cube_edges(u):
    result = set()
    for i, e in enumerate(dirs):
        for f in [bond(u,i), bond(add(u,e,-1),i)]:
            result.update(geometry(f)[1].values())
    assert len(result)==12
    return result


def ground_geometry(F, mods):
    occupied_edges = {e for f in F for e in geometry(f)[1].values()}
    touching = {v for v in sites if cube_edges(v) & occupied_edges}
    flip = 0
    counted = set()
    lines = set()
    for u in sites:
        w = norm(add(u,d))
        if not plus(u,mods) or plus(w,mods):
            continue
        lines.add(proj(u))
        addable = all(plus(add(w,e,-1),mods) for e in dirs)
        removable = all(not plus(add(u,e),mods) for e in dirs)
        assert not (addable and removable)
        if not addable:
            counted.add(u)
        if not removable:
            counted.add(w)
        flip += addable + removable
    assert len(lines)==N and counted==touching and len(touching)==2*N-flip
    stats["ground_diagonal_lines"] += N


def triggers(mods, i):
    # Include the entire fundamental cell. Minuses with two positive
    # predecessors must lie in this finite range of coordinate sums.
    for u in sites:
        if plus(u,mods):
            continue
        if any(plus(add(u,e),mods) for e in dirs):
            continue
        if all(plus(add(u,e,-1),mods) == (j!=i) for j,e in enumerate(dirs)):
            yield u


def exercise(mods, F, i):
    if any(j>=i and not plus(u,mods) for u,j in F):
        return
    marks = tuple(triggers(mods,i))
    if not marks:
        return
    # Test all singles, pairs, triples and the full set (if independent).
    for k in sorted(set([*range(1,min(3,len(marks))+1),len(marks)])):
        for choice in it.combinations(marks,k):
            selected = set(choice)
            if any(norm(add(u,e)) in selected for u in choice for e in dirs):
                continue
            new = mods ^ selected
            G = faces(new)
            assert len(G) == len(F)+2*k
            assert {norm(add(u,dirs[i])) for u,j in G if j==i and not plus(u,new)} == selected
            assert all(plus(u,new) for u,j in G if j>i)
            if i == 2:
                assert connected_and_projection(G,new)
            stats["injections_axis_"+str(i+1)] += 1
            stats["max_simultaneous_insertions"] = max(stats["max_simultaneous_insertions"], k)


def minors():
    a, b = 1/3, -math.sqrt(3)/(2*math.pi)
    # Hexagon black and white coordinates used by the periodic kernel.
    B = [(0,0),(1,0),(0,1)]
    W = [(1,0),(1,1),(0,1)]
    G = [[a if add(w,u,-1) in [(0,0),(1,0),(0,1)] else b for w in W] for u in B]
    val = 0
    for p in it.permutations(range(3)):
        inv = sum(p[i]>p[j] for i,j in it.combinations(range(3),2))
        val += (-1)**inv * math.prod(G[i][p[i]] for i in range(3))
    for i,j in it.combinations(range(3),2):
        assert abs(G[i][i]*G[j][j]-G[i][j]*G[j][i]-(a*a-a*b)) < 1e-14
    assert abs(val-(2*a+b)*(a-b)**2) < 1e-14
    print("bubble coefficient",6-6*val)
    print("insertion lower coefficient",3*(a*a-a*b-val))


def at_level(x,y,level):
    return x,y,level-x-y


def split_grid():
    """Check the nearest-neighbor realization of the triangular height."""
    def pair(x,y):
        return (x+y)//2, y
    for i,j in it.product(range(-4,5), repeat=2):
        x = 2*i-j
        assert pair(x,j) == pair(x+1,j) == (i,j)
        assert pair(x+2,j) == (i+1,j)
        assert pair(x,j+1) == (i,j+1)
        assert pair(x+1,j+1) == (i+1,j+1)
        stats["split_grid_sites"] += 1


base = {(at_level(x,y,-1),i) for x,y,i in it.product(range(n),range(n),range(3))}
sites = [at_level(x,y,z) for x,y,z in it.product(range(n),range(n),range(-6,6))]
patch = [at_level(x,y,z) for x,y,z in it.product(range(2),range(2),range(-2,1))]


def main():
    split_grid()
    for mask in range(1<<len(patch)):
        mods = {u for i,u in enumerate(patch) if mask>>i & 1}
        F = faces(mods)
        stats["spin_configurations"] += 1
        if connected_and_projection(F,mods,count_collisions=True):
            stats["connected_sheets"] += 1
        if len(F)==N:
            stats["ground_states"] += 1
            ground_geometry(F,mods)
        for i in range(3):
            exercise(mods,F,i)
    for i in range(3):
        assert stats["injections_axis_"+str(i+1)]>0
    assert not good_hits - projected_hits
    stats["ordered_sheet_pairs"] = stats["connected_sheets"]**2
    stats["coincident_good_columns"] = sum(c*c for c in good_hits.values())
    stats["coincident_regular_vertices"] = sum(c*c for c in projected_hits.values())
    assert 0 < stats["coincident_good_columns"] <= stats["coincident_regular_vertices"]
    print(dict(stats))
    minors()


if __name__ == "__main__":
    main()
