"""Integer check of every normalized displacement through M=64."""
from collections import Counter

step = {'R': (1, 0), 'U': (0, 1), 'L': (-1, 0), 'D': (0, -1)}


def require(ok, data):
    if not ok:
        raise ArithmeticError(data)


def route(q, s):
    # Initial T and final B runs have the specified immediate returns removed.
    upper = 'U' + 'RR' * s + 'D' if s else ''
    lower = 'D' + 'RR' * s + 'U' if s else ''
    return ('UR' * q + upper + 'R' + 'DLLURULLDR' * s
            + 'DLULDR' * q + 'RU' * q + lower)


def walk(word, M, q):
    point = (0, 0)
    labels = {point: point}
    flow = Counter()
    for letter in word:
        dx, dy = step[letter]
        x, y = dest = point[0] + dx, point[1] + dy
        require(0 <= x <= M and -1 <= y <= q+1, (M, q, dest))
        labels.setdefault(dest, dest)
        labels[point], labels[dest] = labels[dest], labels[point]
        edge = tuple(sorted((point, dest)))
        flow[edge] += 1 if point < dest else -1
        point = dest
    require(point == (M, q), (M, q, point))
    return ({p: a for p, a in labels.items() if p != a},
            {e: k for e, k in flow.items() if k})


def main():
    cases = steps = 0
    for M in range(1, 65):
        for q in range((M-1) % 2, M, 2):
            s = (M-q-1)//2
            path = route(q, s)
            require(len(path) == 7*M + 3*q - 2 - 4*(s == 0), (M, q, len(path)))
            changed, flow = walk(path, M, q)
            require(changed == {(0, 0): (M, q), (M, q): (0, 0)}, (M, q, changed))
            _, target = walk('RU'*q + 'R'*(M-q), M, q)
            require(flow == target, (M, q, 'flow'))
            cases += 1
            steps += len(path)
    print('Exchange, length, support and signed flow passed', cases, 'routes,', steps, 'steps')


if __name__ == '__main__':
    main()
