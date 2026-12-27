"""Independent integer audit of the H19 projected integral and scalar bounds.

Run with python -I -B -S -O audit_integral.py. See AUDIT.md for the proof.
The H13 functional inequality and 3/4 trial contraction are external inputs.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, isqrt
from pathlib import Path


SCALE = 1 << 84
HALF = 512
RHO = Q(7, 8)
B = -Q(162613, 200000)
MU0 = Q(1041466727786596844, 576460752303423488)
T = -Q(858591473, 10**9)
TRIAL_DENSITY = Q(3, 4)


def require(test, reason):
    if not test:
        raise ArithmeticError(reason)


def cosine_grid(n):
    """Inclusive integer enclosures of SCALE*cos(pi*j/n), 0 <= j <= n."""
    require(n >= 2 and not n & (n-1), "dyadic denominator")
    grid = [(SCALE, SCALE), (0, 0), (-SCALE, -SCALE)]
    while len(grid) < n+1:
        half = [(isqrt((SCALE+l)*SCALE//2),
                 min(SCALE, 1+isqrt((SCALE+u)*SCALE//2)))
                for l, u in grid[:-1]]
        grid = half + [(0, 0)] + [(-u, -l) for l, u in reversed(half)]
    require(len(grid) == n+1 and all(-SCALE <= l <= u <= SCALE for l,u in grid),
            "cosine intervals")
    return grid


def pi_bounds():
    """Inscribed and circumscribed regular polygons, using half angles."""
    n = 1 << 16
    # Start at pi/2. Compute only the first node of each refined grid.
    l = u = 0
    for _ in range(n.bit_length()-2):
        l, u = (isqrt((SCALE+l)*SCALE//2),
                isqrt((SCALE+u)*SCALE//2)+1)
    a = Q(n*isqrt(SCALE**2-u**2), SCALE)
    b = Q(n*(isqrt(SCALE**2-l**2)+1), l)
    require(Q(31415926,10**7)<a<b<Q(31415927,10**7), "polygon pi enclosure")
    return a,b


def projected(x, ell100, b100, grid, error):
    """Sum full-period chord estimates. The two parameters are in hundredths."""
    p = x/2
    j, k = p.numerator, p.denominator
    full = [u for l,u in grid] + [u for l,u in reversed(grid[1:-1])]
    # All entries of K are in units 1/(100*SCALE).
    unit = 100*SCALE
    norm = k*unit
    value = count = 0
    # Fold the full sum by the multiplicity of each cosine value.
    multiplicity = {}
    for u in full:
        multiplicity[u] = multiplicity.get(u,0)+1
    for u, nu in multiplicity.items():
        for v, nv in multiplicity.items():
            t = -400*(u+v)
            a = (k-j)*(t-ell100*SCALE)
            d = j*(t+8*unit-ell100*SCALE)
            square = j*(k-j)*(t+b100*SCALE)**2
            # Candidate y lower-bounds the sum of negative eigenvalues of
            # norm * D_p^(1/2) K D_p^(1/2). Certify by principal minors.
            root = isqrt((a-d)**2+4*square)
            y = min(0, a+d, (a+d-root-1)//2)
            require(y<=0 and y<=a+d and y<=a and y<=d and
                    (a-y)*(d-y)>=square, "node lower bound")
            value += nu*nv*y
            count += nu*nv
    require(count == (2*HALF)**2, "full grid count")
    energy = Q(ell100,100)*p + Q(value, norm*count) - error
    print("PASS projected density", x, "nodes", count,
          "energy lower in billionths", energy*10**9//1)
    return energy


def slater_bound():
    # Independent positive expansion at M=7/2, using squared walk counts.
    m = Q(7,2)
    z0 = 1-(m/6)**2
    # A degree-24 truncation and the exact binomial coefficients.
    def coeff(i):
        return Q(comb(2*i,i),(2*i-1)*4**i)
    moments = [sum(comb(i,k)*z0**(i-k)*Q(-1,36)**k*comb(2*k,k)**2
                   for k in range(i+1)) for i in range(25)]
    tail = coeff(25)*z0**25/(1-z0)
    upper = 2+m*m/8-6*(1-sum(coeff(i)*moments[i] for i in range(1,25))-tail)
    require(upper<-Q(465,1000), "half-filled trial")
    print("PASS half-filled Slater upper below -0.465")


def audit():
    pi_lo,pi_hi = pi_bounds()
    slater_bound()
    mu_lo = (B-T)/(RHO-TRIAL_DENSITY)
    mu_hi = (-Q(465,1000)-B)/(1-RHO)
    require((mu_lo,mu_hi)==(Q(364211784,10**9),Q(278452,10**5)), "field")
    small = cosine_grid(8)
    s_lo,s_hi = [Q(2*x,SCALE) for x in small[3]]
    c_hi = Q(4*small[1][1], SCALE)/pi_lo
    z = Q(3,8)**2/16
    disk = Q(1,8)+(c_hi*z+2*(c_hi+s_hi/8)*z*z)/(4-mu_hi+s_lo*z)
    require(disk<Q(133621,10**6), "disk")
    require(2*pi_hi/17<Q(3,8) and 2*(2*pi_hi/24)**2<Q(3,8)**2, "periods")
    print("PASS disk and field endpoints")
    grid = cosine_grid(HALF)
    error = 8*(1-Q(cosine_grid(2*HALF)[1][0],SCALE))
    require(0<error<Q(38,10**6), "chord error")
    require(MU0>mu_lo, "monotonicity in upper contact endpoint")
    target = Q(2278,10**4)
    cut1,cut2 = Q(988,1000),Q(999,1000)
    require(2*(cut1-RHO)<target, "first contact interval")
    for cut,high,x,ell,b,low in (
            (cut1,cut2,Q(46,100),-258,424,-Q(1152,1000)),
            (cut2,Q(1),Q(47,100),-247,416,-Q(11614,10000))):
        lower = projected(x,ell,b,grid,error)
        slope = (B+MU0*(cut-RHO)-T)/(cut-TRIAL_DENSITY)
        require(0<x<TRIAL_DENSITY<RHO<cut<high<=1, "interval order")
        require(lower>low and low-T+(TRIAL_DENSITY-x)*slope>0, "excluded density")
        # On [0,1], the degree-four truncation is already an upper bound.
        holes = high-RHO
        z = pi_lo*holes/(high-x)
        require(0<z<pi_hi*holes/(high-x)<1, "sinc argument")
        bound = 2*holes*(1-z*z/6+z**4/120)
        require(bound<target, "amplitude")
        print("PASS contact cut",cut,"amplitude upper in billionths",
              -((-bound)*10**9//1))
    print("PASS independent H19 amplitude bound < 0.2278")


def check_files():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--h13",type=Path,help="optional pinned H13-energy-lower/Solution.lean")
    parser.add_argument("--trial34",type=Path,help="optional pinned H3/submission/wang/trial34.json")
    args = parser.parse_args()
    if args.h13:
        raw = args.h13.read_bytes().replace(b"\r\n",b"\n")
        require(sha256(raw).hexdigest()=="a82c8aafe172f141a2055c7f58aba2de6e5e276825a862bdf51a088328538559",
                "H13 source identity")
        lines = raw.decode("utf8").splitlines()
        require("refine energy_of_functional ((2 * M - κ) / (2 * L))" in lines[11400]
                and all(s in lines[23764] for s in (
                    "(L := 576460752303423488)", "(M := 1041466727786596844)",
                    "(κ := 0)", "(An := 162613)", "(Ad := 200000)")), "H13 parameters")
        print("PASS H13 source identity and parameters")
    if args.trial34:
        raw = args.trial34.read_bytes().replace(b"\r\n",b"\n")
        require(sha256(raw).hexdigest()=="a9f347feaa9b5a3724a8d82d70120bb7ad5b4f46d54998b49f8bdee4dda18a4f",
                "H3 trial record identity")
        values = json.loads(raw)
        nu,h = int(values["norm"]),int(values["energy"])
        require(nu>0 and Q(h,64*nu)<T, "H3 trial comparison")
        print("PASS H3 stored norm and energy comparison")


if __name__=="__main__":
    check_files()
    audit()
