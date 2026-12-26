"""Exact rational dimer test. See INSERTION.md, Section 2."""
from fractions import Fraction as Q


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def sc(t):
    return 2*t/(1+t*t), (1-t*t)/(1+t*t)


def check(c, bonus, lo=Q(0), hi=Q(12)):
    st, ct = sc(Q(67657,10**6))
    sp, cp = sc(Q(-32508,10**6))
    alpha = Q(69412,10**6)
    sine = 2*sp*cp
    plus, minus = st*cp+ct*sp, ct*cp+st*sp
    W = (0,3,8,13)
    require(0 <= lo <= hi and alpha > 0 and c > 0 and bonus >= 0, 'signs')
    tests = []
    for a in range(4):
        for b in range(a+1):
            d = a+b
            E = c*(d+1)+bonus
            for r in range(min(2,b)+1):
                if b:
                    require(W[a]+W[b] >= Q(r*r*d,a*b), 'convex norm')
                for u in (lo,hi):
                    X = 2*plus/alpha + 1 - (u/2+E)*sine
                    extra = 4*X*r + 4*X*X*a*b/d if b else Q(0)
                    T = W[a]+W[b]+extra
                    rad = d*(d*u*u/4+T)
                    B = (u*st*st-4*st*ct+E-2*alpha*d*minus
                         +alpha**2*((u/2+E-sine)*d-2*sine*r))
                    # The target is B + alpha^2 sqrt(rad) < 0.
                    require(B < 0 and rad >= 0 and B*B > alpha**4*rad,
                            ('target',a,b,r,u))
                    # Rationalize the difference, upper-bound its denominator.
                    slack = (B*B-alpha**4*rad)/(-2*B)
                    tests.append((slack,a,b,r,u))
    gap, a, b, r, u = min(tests)
    print('PASS CS dimer c',c,'bonus',bonus,'interval',lo,hi,'triples',len(tests)//2,
          'smallest lower bound at',(a,b,r),u,'slack floor in trillionths',gap*10**12//1)


if __name__ == '__main__':
    check(Q(78549266, 10**9), Q(155, 1000), Q(11996, 1000), Q(12))
