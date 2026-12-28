"""Rational certificates for the parity and saturation estimates. Python 3."""
from fractions import Fraction as F
from math import comb


def bernstein(values):
    """Bernstein coefficients from equally spaced values, degree <= len(values)-1."""
    n = len(values)-1
    if not n:
        return values
    coeff = [F(0)]*(n+1)
    basis = [F(1)]
    for j in range(n+1):
        for i, v in enumerate(basis):
            coeff[i] += v*values[0]
        values = [b-a for a, b in zip(values, values[1:])]
        # Newton basis binomial(n*t, j+1) from binomial(n*t, j)
        basis = [(n*u-j*v)/(j+1) for u, v in zip([0]+basis, basis+[0])]
    return [sum(coeff[j]*comb(i,j)/comb(n,j) for j in range(i+1))
            for i in range(n+1)]


def certify(name, f, nx, ny, left, right, bottom, top, reject=None):
    """Exact tensor Bernstein test. Subdivide mixed boxes into four."""
    passed = []

    def visit(a, b, c, d, depth):
        if reject is not None and reject(a, c):
            return
        rows = [bernstein([f(a+(b-a)*F(i,nx), c+(d-c)*F(j,ny or 1))
                           for i in range(nx+1)]) for j in range(ny+1)]
        lower = min(min(bernstein(col)) for col in zip(*rows))
        if lower > 0:
            passed.append(lower)
            return
        if depth > 12:
            raise ArithmeticError((name, a, b, c, d, lower))
        h, k = (a+b)/2, (c+d)/2
        for v, w in [(a,h),(h,b)]:
            for r, s in ([(c,k),(k,d)] if ny else [(c,d)]):
                visit(v,w,r,s,depth+1)

    visit(*map(F, (left,right,bottom,top)), 0)
    print(f"{name:28s} boxes {len(passed):4d}   min coefficient {float(min(passed)):.9g}")


def scaled_derivative(l, x, last):
    c = F(1)
    result = F(l)
    for j in range(1,last+1):
        c *= -x/(2*j*(2*l+2*j+1))
        result += (l+2*j)*c
    return result


if not __debug__:
    raise RuntimeError("Run without -O for the scalar checks")

# Odd Neumann sectors. Degree one up to 11.1 is in the proposal.
certify("-j1' factor upper", lambda x,_: -scaled_derivative(1,x,12),
        12,0,"11.1","19.1",0,0)
certify("j3' factor lower", lambda x,_: scaled_derivative(3,x,11),
        11,0,0,"19.1",0,0)
for l in (1,3):
    j = 11
    assert F("19.1")*(l+2*j+2) < 2*(j+1)*(2*l+2*j+3)*(l+2*j)
a = F("1.374")
assert F(47,53)*F("1.55") > a
assert F(47,53)*(F("19.1")/F("4.34")-1) > 3
certify("sixth moment residual", lambda d,_:
        F("1.2")**2-F(27,7)*(1+F(10,3)*d)+F(81,25)*(1+d)**2,
        2,0,"0.075",F(1,9),0,0)

# Absolute axial mean. p=s^2 and z are nonnegative.
K = F(16,9)
C = 1+1/a
kappa = 3/a-1
assert 12/a-3*C*kappa > 0
assert 1+F("2.4")*F(".71")+4*F(".71")**2 < 4*a*C


def R(p,z):
    return 1-(a-1)*p-2*z*z


def margins(p,z):
    v = 1+F("2.4")*z+4*z*z
    f = 1+p+z*z+R(p,z)/a
    A = (K-C*R(p,z))*f-p*v
    B = 3*C*f-kappa*(K-C*R(p,z))-4*R(p,z)/a
    return A, B, A*B-4*p*v*R(p,z)/a


assert F("2.68")*(a-1)>1 and 2*F(".71")**2>1
for i,(nx,ny) in enumerate([(2,4),(1,2),(3,6)]):
    certify(("axial A","axial B","axial determinant")[i],
            lambda p,z: margins(p,z)[i],nx,ny,0,"2.68",0,".71",
            lambda p,z: R(p,z)<0)
assert K/(1+K) == F(4,5)**2


# Test against the squared first-mode amplitude.
def moment_slack(t,d,s2):
    V = F(3,5)*(1+d)*(1+2*t)-1
    return ((5+50*s2)*V**2 + (1+V)**2
            - F(9,35)*(1+F(10,3)*d)*(-3+18*t+6*s2))


for s2 in [F(0),F(".09")]:
    certify("variance at s^2="+str(s2),lambda t,d: moment_slack(t,d,s2),
            2,2,".41",1,".075",F(1,9))


def threshold(s,w):
    H2 = (F(".1")*(F(".5")+s)*(1-w*w)-s*s)/F("1.2")
    V = F(".29")-F("1.29")*s*s
    return ((V-H2)**2-4*H2*(V*(w+F(".35"))**2+(5+50*s*s)*V**2/2))


certify("threshold contradiction",threshold,8,4,0,".3",0,1)
assert F(".994")**2 > F(5,6)+F(".11")**2/F(".08")
assert F("1.55")*F(".9")-F(".1")-F(".08") > F("1.2")
assert (F("19.1")/F("4.34")-1)*F(".9")-F(".1")-F(".08") > F("2.4")
assert F(".1")*(F(".5")+F(".3")) < F(".3")**2
assert F(".0525")/F("1.2") < F(".21")**2
assert F("1.21")**2/12 < F(".35")**2
assert F(".29")-F("1.29")*F(".09") > F(".21")**2
# Transverse circulation. j is the third-row norm of skew C.
rho = F(".452")
c0 = F(".994")
j = F(".036")
T = F(".113")
R0 = F(".081")
assert F(".032")**2*F(5,4) < j**2
assert F(5,6)*F(".53") + F(".11")**2/F("1.252") < rho
assert c0-j/T > 0 and (c0-j/T)**2 > rho
assert j*j/((c0*c0-rho)*F(".374")) < R0**2
M2 = F(".34")
s2 = F(".022")
H2 = F(".0193")
V = F(".261")
assert F(".36")-T*T-R0*R0 > M2
assert (F(".53")*T*T+F(".08")*R0*R0)/M2 < s2
assert R0*R0/M2 < H2
assert F(".29")-F("1.29")*s2 > V > H2
assert 4*H2*((F(".64")+T*T)/(M2*V)+(5+50*s2)/2) < (1-H2/V)**2
print("All rational checks passed. Decimals above are rounded for display.")
