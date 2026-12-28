"""Finite checks for the local wall proof and the cyclic spacing bound."""
from itertools import product


def spins(v):
    return ''.join(str(x) for x in v)


def runs(v):
    return sum(x == 1 and (i == 0 or not v[i-1]) for i, x in enumerate(v))


def walls(v):
    return sum(a == 1 and b == 0 for a, b in zip(v, v[1:]))


def local(L, same):
    # Interior sites may only copy some adjacent color.
    # Each end may create a mismatch only with an allowed new color.
    count = drops = 0
    quantity = runs if same else walls
    for v in product((0, 1), repeat=L):
        for i in range(L):
            new = 1-v[i]
            if i == 0:
                if new == 1 and new != v[1]:
                    continue
            elif i == L-1:
                if new == int(same) and new != v[-2]:
                    continue
            elif new != v[i-1] and new != v[i+1]:
                continue
            u = v[:i]+(new,)+v[i+1:]
            delta = quantity(u)-quantity(v)
            if delta > 0:
                raise ArithmeticError((spins(v), spins(u), delta))
            if 0 < i < L-1 and v[i-1] == v[i+1] and delta != -1:
                raise ArithmeticError('annihilation')
            count += 1
            drops += delta < 0
    return count, drops


def reachability(L):
    # A path of wall positions can depart in both directions only at
    # positions 1 and L-1, where a boundary annihilation is possible.
    # A left endpoint can never depart from L-1 to L.
    assert L >= 4
    left_endpoints = [b for b in range(L) if set(range(1, b)) <= {1}]
    assert max(left_endpoints) == 2
    # An isolated interface would need bidirectional departure at every
    # position from 1 through L-1.
    assert set(range(1, L)) - {1, L-1}
    if L >= 5:
        assert max(left_endpoints) < L-max(left_endpoints)


def spacing(N):
    # 0 is ordinary. 1 and 2 are the chosen forcing sweeps.
    allowed = 0
    least = N
    for word in product(range(3), repeat=N):
        anchors = [i for i, t in enumerate(word) if t]
        if not anchors:
            continue
        changes = 0
        for i, j in zip(anchors, anchors[1:]+[anchors[0]+N]):
            changes += word[i] != word[j % N]
            if j-i > 4+(word[i] != word[j % N]):
                break
        else:
            F = len(anchors)
            if N > 4*F+changes or N > 5*F or (N == 5*F and F % 2):
                raise ArithmeticError(word)
            least = min(least, F)
            allowed += 1
    return allowed, least


def scores():
    count = 0
    # Actual unforced switch at i with right neighbor already active.
    # Even the largest possible eventual firing score of the other
    # neighbor after the switch must be negative.
    for w, v, c in product(range(1, 12), repeat=3):
        if not v < c < w+v:
            continue
        for pending in range(-10, c-v):
            if pending-w >= 0:
                raise ArithmeticError((w, v, c, pending))
            count += 1
    return count


if __name__ == '__main__':
    print('local score cases:', scores())
    for same in (True, False):
        results = [local(L, same) for L in range(2, 13)]
        print('same forbidden color' if same else 'opposite forbidden colors',
              'updates, strict drops:', *(sum(x) for x in zip(*results)))
    for L in range(4, 513):
        reachability(L)
    print('wall position checks: 4 through 512')
    for N in range(3, 12):
        print('N, allowed labeled words, least F:', N, *spacing(N))
