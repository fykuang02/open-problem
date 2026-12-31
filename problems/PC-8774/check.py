"""Enumerate increasing rooted trees with marked terminal rays."""
from itertools import product, combinations
total = 0
for n in range(2, 9):
    for parents in product(*(range(j) for j in range(1,n))):
        children = [[] for _ in range(n)]
        for j,a in enumerate(parents,1):
            children[a].append(j)
        leaves = [i for i, row in enumerate(children) if not row]
        paths = {}
        for i in leaves:
            path = [i]
            while path[-1]:
                path.append(parents[path[-1]-1])
            paths[i] = path[::-1]
        splits = set()
        for u,v in combinations(leaves,2):
            k = next(i for i,(a,b) in enumerate(zip(paths[u],paths[v])) if a!=b)
            splits.add(paths[u][k-1])
        assert splits == {i for i,row in enumerate(children) if len(row)>1}
        assert len(splits) <= len(leaves)-1
        # Reverse toward the common end outside the root. External branches
        # enter at the leaves and a single edge leaves at the root.
        assert sum(max(len(row),1)-1 for row in children) == len(leaves)-1
        total += 1
print("tree checks", total)
