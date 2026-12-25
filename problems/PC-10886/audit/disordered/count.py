"""Count the entire memory-16 state space without BFS, keys, or transitions."""

import numpy as np
from numba import njit


@njit
def enumerate_words():
    # In a backwards word of age m and endpoint r, m+|r|_1 never decreases
    # as the word grows. Every word satisfying the cutoff is reachable from
    # the forward root by traversing it in reverse. Each partial forward
    # walk is also within the cutoff by the triangle inequality.
    totals = np.zeros((16,2), np.int64)
    used = np.zeros((19,19,19), np.int8)
    pos = np.zeros((17,3), np.int64)
    choices = np.zeros(17, np.int64)
    axes = np.zeros(17, np.int64)
    depth = 0
    while depth >= 0:
        x,y,z = pos[depth,0]+9,pos[depth,1]+9,pos[depth,2]+9
        if choices[depth] == 0:
            used[x,y,z] = 1
            totals[depth,0] += 1
            # Labelled moves at the *origin* of the backwards walk.
            blocked = (used[8,9,9]+used[10,9,9]+used[9,8,9]+
                       used[9,10,9]+used[9,9,8]+used[9,9,10])
            totals[depth,1] += 6-blocked
        d = choices[depth]
        # Introduce only the next unused axis with positive first sign.
        if d >= min(6, 2*axes[depth]+1):
            used[x,y,z] = 0
            depth -= 1
            continue
        choices[depth] += 1
        for a in range(3):
            pos[depth+1,a] = pos[depth,a] + ((1 if d%2==0 else -1) if d//2==a else 0)
        i,j,k = pos[depth+1,0],pos[depth+1,1],pos[depth+1,2]
        if abs(i)+abs(j)+abs(k)+depth+1 > 16 or used[i+9,j+9,k+9]:
            continue
        axes[depth+1] = max(axes[depth], d//2+1)
        depth += 1
        choices[depth] = 0
    return totals


if __name__ == "__main__":
    counts = enumerate_words()
    print("age, states, arcs")
    for age,(states,arcs) in enumerate(counts):
        print(age,states,arcs)
    total = tuple(map(int, counts.sum(axis=0)))
    print("total", *total)
    if total != (12994574,53221763):
        raise ArithmeticError("suffix counts")
