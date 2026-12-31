def gkl(x, i):
    if x(i):
        return x(i+1) or x(i+3)
    return x(i-1) and x(i-3)


def mark(x, i):
    return (x(i) and x(i+1)) or (x(i-1) and not x(i) and not x(i+1) and x(i+2))


def local():
    # sites -4,...,+6 cover every queried dependency for k=0.
    count = 0
    for mask in range(1 << 11):
        def x(i):
            assert -4 <= i <= 6
            return (mask >> (i+4)) & 1
        if mark(lambda j: gkl(x, j), 0):
            count += 1
            assert any(mark(x, j) for j in range(1, 5))
        if x(0) and gkl(x, 0):
            assert any(mark(x, j) for j in range(3))
    print("Local witnesses among 2048 words:", count)


def exponent():
    # The endpoint 5^alpha = 1 + 2^alpha exceeds 0.563.
    assert 5**563 * 1000**1000 < 2475**1000
    assert 2**563 * 1000**1000 > 1477**1000
    print("alpha > 563/1000")


if __name__ == "__main__":
    local()
    exponent()
