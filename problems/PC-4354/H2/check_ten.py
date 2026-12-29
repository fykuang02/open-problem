"""Integer certificate for the two cap values and the inequality in TEN.md."""
from fractions import Fraction as F
from math import isqrt
from check_energy import check, floor_energy, down, target, V

S = 1 << 36
H, B = F(1911, 1000), F(183, 1000)
b = B.numerator*S // B.denominator


def bounds(p, step):
    # All inputs and outputs are in units of 1/S. Split until the cell lies
    # in a single closed branch. Both caps are tested at shared endpoints.
    q = p+step
    if 11*S//16 <= p and q <= 59*S//64:
        c = 7*S//8
    elif q <= 11*S//16 or p >= 59*S//64:
        c = 7*S//10
    else:
        return None
    # u lower-bounds sqrt(p/(1-p)) on the cell. Bound rho and then
    # sigma^2 from below using the upper bound on rho in both subtractions.
    u = isqrt(S*S*p//(S-p))
    lo = min(c, 2*u)
    hi = c+1 if q == S else min(c+1, 2*(isqrt(S*S*q//(S-q))+1))
    sigma2 = S*S-hi*hi-(max(0, 2*hi-u)**2+2)//3
    return None if sigma2 < 0 else (lo, isqrt(sigma2))


def certify(i, j, step):
    x, y = bounds(i, step), bounds(j, step)
    if x is None or y is None:
        return False
    k = H.numerator*(2*x[0]*y[0]+x[1]*y[1]) // (2*S*H.denominator)
    a, d = i+step, j+step
    p0, p1 = i*j//S, (a*d+S-1)//S
    q0, q1 = (S-a)*(S-d)//S, ((S-i)*(S-j)+S-1)//S
    # [m,M] bounds the larger product and [l,e] the smaller.
    m, M, l, e = max(p0, q0), max(p1, q1), min(p0, q0), min(p1, q1)
    # Combine AM-GM with the direct lower bound m-sqrt(M*e).
    J = b + k*m//S + max(0, (m-e)//2, m-isqrt(M*e)-1)
    C = J*J-M*S
    L = 2*(S+k)*J-(S+M-l)*S
    Q = k*(2*S+k)
    return C >= 0 and (L >= 0 or L*L <= 4*Q*C)


def cover():
    stack = [(0, 0, S)]
    count = area = depth = 0
    while stack:
        i, j, step = stack.pop()
        if certify(i, j, step):
            count += 1
            area += step*step
            depth = max(depth, S.bit_length()-step.bit_length())
        else:
            check(step > 1, (i, j, step))
            step //= 2
            stack.extend((i+a, j+c, step) for a in (0, step) for c in (0, step))
    check(area == S*S, "incomplete cover")
    print("full square: leaves", count, "max depth", depth)


def main():
    cover()
    h = F("1.91196889")
    base = floor_energy(h, F("10.27142544"))
    check(h >= H, "momentum witness")
    for m in range(1, 11):
        energy = base - 8*m*B/V
        check(energy > target, "ten factors")
        print(m, "AGPs", down(energy))
    check(base-8*B/V > -F("0.707538"), "one factor")
    check(base-80*B/V > -F("0.759006"), "ten factors")


if __name__ == "__main__":
    main()
