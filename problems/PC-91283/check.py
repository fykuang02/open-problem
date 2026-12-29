from itertools import permutations
import numpy as np

# Orbitals by site, then spin. All six states with two particles.
states = [x for x in range(16) if x.bit_count() == 2]
H = np.zeros((6,6))
for col,x in enumerate(states):
    H[col,col] = 12*((x&3 == 3)+(x>>2 == 3))
    for j in range(4):
        i = j ^ 2
        if x>>j & 1 and not (x>>i & 1):
            y = x ^ (1<<j)
            sign = ((x % (1<<j)).bit_count()+(y % (1<<i)).bit_count())%2
            H[states.index(y^(1<<i)), col] += 2*sign-1
assert np.allclose(H,H.T)
assert abs(np.linalg.eigvalsh(H)[0]-(6-40**0.5))<1e-12
K=8
edges=[(i,(i+1)%K) for i in range(K)]+[(i,i+K//2) for i in range(K//2)]
count=np.zeros((K,K),int)
changes=0
for p in permutations(range(K)):
    mapped={tuple(sorted((p[i],p[j]))) for i,j in edges}
    for i,j in mapped:
        count[i,j]+=1
    q=(p[1],p[0])+p[2:]
    changes=max(changes,len(mapped-{tuple(sorted((q[i],q[j]))) for i,j in edges}))
assert set(count[np.triu_indices(K,1)])=={17280}
assert changes<=6
print("Dimer energy %.10f" % np.linalg.eigvalsh(H)[0])
print("edge multiplicity",count[0,1],"over 40320 permutations")
print("maximum replacements under the tested swap",changes)
