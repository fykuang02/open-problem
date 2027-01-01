# Exact support checks in hundredths of a length unit.
def spans(x, p, m):
    return [x[(i+m) % len(x)] - t + p*((i+m)//len(x))
            for i, t in enumerate(x)]

a = [0, 490, 2100, 2500, 2700, 3100, 4710]
b = [-10, 10, 505, 2100, 2500, 2700, 3100, 4695]
for m in range(1, 8):
    left, right = max(spans(a, 5201, m)), min(spans(b, 5199, m+1))
    assert left > right
    print(m, left, right)
x = [0, 5, 21, 25, 27, 31, 47]
y = sorted(x+[(i-12) % 52 for i in x])
print(y)
assert min(spans(y, 52, 2)) == 6
assert [i for i, h in zip(y, spans(y, 52, 1)) if h >= 5] == [0,35,40,47]
