from math import lcm
import numpy as np


def system(n):
    # Columns scaled by den**column_size. Sleep rate 1/10.
    den = lcm(*range(1, n+2))
    cols = [{0: 1}]
    for mask in range(1, 1 << n):
        i = mask.bit_length()-1
        col = {}
        for subset, x in cols[mask ^ (1 << i)].items():
            for j, coefficient in ((i, 11), (i-1, -5), (i+1, -5)):
                left = right = j
                while 0 <= left < n and (subset >> left) & 1:
                    left -= 1
                while 0 <= right < n and (subset >> right) & 1:
                    right += 1
                if left == right:
                    values = [(j, den)]
                else:
                    k = den//(right-left)
                    values = [(left, k*(right-j)), (right, k*(j-left))]
                for k, v in values:
                    out = subset | (1 << k) if 0 <= k < n else subset
                    col[out] = col.get(out, 0) + x*coefficient*v
        cols.append({key: v for key, v in col.items() if v})
        assert sum(col.values()) == den**mask.bit_count()
    return den, cols


def certificate(n):
    d, cols = system(n)
    size = 1 << n
    matrix = np.zeros((size, size))
    for i, col in enumerate(cols):
        scale = d**i.bit_count()
        for j, entry in col.items():
            matrix[j, i] = entry/scale
    scale = 1 << 110
    unit = d**n
    y = [0]*size
    for step in range(12):
        residual = [0]*size
        residual[-1] = unit*scale
        for i, col in enumerate(cols):
            coeff = y[i] * d**(n-i.bit_count())
            for j, a in col.items():
                residual[j] -= coeff*a
        err = sum(map(abs, residual))
        if err*10**16 <= unit*scale:
            break
        rhs = np.array([u/unit for u in residual])
        for i, value in enumerate(np.linalg.solve(matrix, rhs)):
            y[i] += round(float(value))
    else:
        raise ArithmeticError("residual too large")
    bins = [0]*(n+1)
    for i, val in enumerate(y):
        bins[i.bit_count()] += val
    return bins, scale


if __name__ == "__main__":
    # Compare the four-site mean to the exact earlier result.
    b, s = certificate(4)
    num = 229349344825845385387
    den = 1826136366817620201265
    assert abs(sum(i*v for i, v in enumerate(b))*den-5*s*num)*10**16 <= 4*s*den
    print("4 sites: earlier mean enclosed")
    n = 12
    b, s = certificate(n)
    tol = 10**16
    # Error in l1 at most 1/tol. Use inequalities over integers only.
    low = sum(i*v for i, v in enumerate(b))*tol - n*s
    assert 100000*low > 24202*n*tol*s
    z = 5
    high = sum(z**i*v for i, v in enumerate(b))*tol + z**n*s
    assert high > 0
    assert ((n+1)*high)**10000 < (tol*s)**10000 * z**(n*4899)
    print("12 sites: l1 residual <= 10^-16")
    print("probability bins enclosed in multiples of 1e-8, k = 0,...,12")
    for i, v in enumerate(b):
        # Use a shared integer interval independent of the LU implementation.
        m = (10**8*v)//s
        assert (v*tol-s)*10**8 > m*tol*s
        assert (v*tol+s)*10**8 < (m+1)*tol*s
        print(i, m, m+1)
    print("24202/100000 < critical density at lambda=1/10 < 4899/10000")
