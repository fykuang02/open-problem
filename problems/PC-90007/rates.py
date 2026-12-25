"""Exact unsigned and signed certificates for count.md and lines.md."""
from itertools import product
import sympy as sy

root = sy.sqrt(2)
R = sy.Rational


def unsigned(r):
    B = [sy.Matrix([[1,1,0],[1,1,0],[R(1,2),R(1,2),0]]),
         sy.Matrix([[0,0,r],[r/2,r,0],[r/3,r/2,0]])]
    S = sy.diag(1,0,0)
    G = sy.eye(3)-S
    M = B[0]+B[1]
    K = M**5
    for a,b,c,d in product((0,1), repeat=4):
        m, h = 3-b-c, (a^b)+(c^d)
        A = [0, R(1,3)**m, (1+R(2*m,3))*R(1,3)**m][h]
        H = (b^c)*(R(1,3+a)+R(1,3+d))/2
        K -= A*B[a]*G*B[b]*S*B[c]*G*B[d]*M
        K -= H*B[a]*S*B[b]*G*B[c]*S*B[d]*M
    return K.applyfunc(sy.expand)


def certificate():
    K = unsigned(root)
    v = (K**4 * sy.ones(3,1)).applyfunc(sy.expand)
    lo = R(354714,100000)
    hi = R(354715,100000)
    assert all(x > 0 for x in K)
    for expr in [v,K*v-lo**5*v,hi**5*v-K*v]:
        assert all(sy.expand(x) > 0 for x in expr)
    print("Unsigned K for r=sqrt(2)")
    for i in range(3):
        print(*(str(K[i,j]) for j in range(3)), sep=" | ")
    print("3.54714 < rho(K)^(1/5) < 3.54715")


def signed(gamma, bias):
    """Direct word enumeration. w=1, r=sqrt(2), gamma and bias rational."""
    from fractions import Fraction as Q
    # 0 = selected, 1 = free without left flag, 2 = free with left flag.
    # Index order is the three states at + time, then the three at - time.
    ll, uu = Q(gamma)-Q(bias), Q(gamma)+Q(bias)
    assert 0 < ll <= uu
    lam = [ll, uu]
    out = [[Q(0) for _ in range(6)] for _ in range(6)]
    # The parity of the number of turns is fixed by the endpoint signs.
    def extend(word, turns, weight):
        i, time = word[-1] % 3, word[-1] // 3
        if len(word) == 6:
            a, b, c, d, _ = turns
            pattern = tuple(int(x%3 == 0) for x in word[1:4])
            q = Q(0)
            if pattern == (0, 1, 0):
                m, h = 3-b-c, (a^b)+(c^d)
                z = ll/(ll+2*uu)
                q = [Q(0), z**m, (1+m*(1-z))*z**m][h]
            if pattern == (1, 0, 1) and b != c:
                d1, d3 = lam[word[1]//3], lam[word[3]//3]
                q = (d1*ll/(ll+(2+a)*uu)+d3*ll/(ll+(2+d)*uu))/(d1+d3)
            out[word[0]][word[-1]] += weight*(1-q)*2**(sum(turns)//2)
            return
        for turn in (0, 1):
            for sel in (0, 1):
                if i == 0 and sel and turn:
                    continue
                neighbors = 0 if i == 0 else i-1 + sel*turn
                rate = lam[time]+neighbors*lam[1-time]
                next_i = 0 if sel else 1+int(i == 0 and turn)
                extend(word+[next_i+3*(time^turn)], turns+[turn], weight/rate)
    for start in range(6):
        extend([start], [], Q(1))
    return sy.Matrix(6, 6, lambda i,j: sy.Rational(out[i][j]) *
                     (root if i//3 != j//3 else 1))


def signed_checks():
    K = signed(1, 0)
    lift = sy.eye(3).col_join(sy.eye(3))
    assert (K*lift-lift*unsigned(root)).applyfunc(sy.expand) == sy.zeros(6,3)
    print("Exact sign merger verified")
    for gamma, bias in [(4,1), (6,3), (10,7)]:
        K = signed(gamma, bias)
        v = sy.ones(6, 1)
        for i in range(10):
            y = (K*v).applyfunc(sy.expand)
            if all(x > 0 for x in v-y):
                print(f"w=1 r=sqrt(2) gamma={gamma} a={bias} rho(K)<1 (power {i})")
                break
            v = y
        else:
            raise AssertionError((gamma, bias))


if __name__ == "__main__":
    assert __debug__
    certificate()
    signed_checks()
