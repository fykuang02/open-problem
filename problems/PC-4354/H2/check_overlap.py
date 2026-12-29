"""Integer cover of the whole pair-occupation square for OVERLAP.md."""
from math import isqrt
from fractions import Fraction as F
from check_energy import check, floor_energy, down, target, V

S = 1 << 36
H = F(1911, 1000)
B = F(2068, 10000)
b = B.numerator*S // B.denominator
cap = 13*S//20


def rho(p):
    if p == S:
        return cap
    return min(cap, isqrt(S*S*p//(S-p)))


def certify(i, j, step):
    # Every probability, coefficient and bound below uses units of 1/S.
    u, v = i+step, j+step
    # min(rho1*rho2 + sqrt(1-rho1^2)*sqrt(1-rho2^2)/2) at a corner
    # by separate concavity. Round the cap interval outwards.
    k = 2*S
    for x in (rho(i), rho(u)+1):
        for y in (rho(j), rho(v)+1):
            r = isqrt((S*S-x*x)*(S*S-y*y))
            k = min(k, H.numerator*(2*x*y+r)//(2*S*H.denominator))
    p0, p1 = i*j//S, (u*v+S-1)//S
    q0, q1 = (S-u)*(S-v)//S, ((S-i)*(S-j)+S-1)//S
    m, M, ell, e = max(p0, q0), max(p1, q1), min(p0, q0), min(p1, q1)
    # J >= B + k*m + (m-ell)/2.
    J = b + k*m//S + max(0, m-e)//2
    C = J*J-M*S
    L = 2*(S+k)*J-(S+M-ell)*S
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
    check(h >= H, "comparison with momentum witness")
    for m in range(1, 10):
        energy = base - 8*m*B/V
        check(energy > target, "nine groups")
        print(m, "AGPs", down(energy))


if __name__ == "__main__":
    main()
