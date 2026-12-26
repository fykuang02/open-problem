"""Finite symbolic and scalar checks for WEAK, NONRESONANT and QUADRATIC.
All arithmetic is integral or rational. Limits, positivity arguments and
the analytic estimates (including 3 < pi < 4) are mathematical inputs.
"""
from fractions import Fraction as F
from collections import defaultdict


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def car_identity(label, terms, pairs):
    """Signed words. When two out-of-order letters are swapped, add their
    scalar anticommutator if specified. Products of scalars are commutative.
    Each odd letter occurs at most once per word. Only the displayed
    anticommutators and the stated disjointness are needed.
    """
    data = defaultdict(int)
    def order(coef, scalar, word):
        for i in range(len(word)-1):
            a,b = word[i:i+2]
            if a > b:
                u,v = word[:i], word[i+2:]
                order(-coef, scalar, u+b+a+v)
                if b+a in pairs:
                    order(coef, scalar+pairs[b+a], u+v)
                return
        data[''.join(sorted(scalar)), word] += coef
    for coef, scalar, word in terms:
        check(len(set(word)) == len(word), "letters")
        order(coef, scalar, word)
    check(not any(data.values()), label)
    print("PASS symbolic", label)


def shells():
    # WEAK G. A,B are x creators, a,b the y annihilators.
    # c=C_x, C=C_y^*. Optional overlap contractions never have to vanish.
    car_identity("G1 with overlap", [
        (1,"","ABcCba"),(1,"","CbaABc"),(-1,"z","ABba"),
        (-1,"x","CbBc"),(-1,"y","CaAc"),(1,"xy","Cc")],
        {"Aa":"x","Bb":"y","Cc":"z","Ac":"p","Bc":"q","Ca":"r","Cb":"s"})
    # NONRESONANT 3. A,B stand for the x factors, a,b for the y adjoints.
    # W,w are the third copy. Their anticommutator is kept in this order
    # and never moved across either third-copy operator.
    common = [(1,"","WABbaw"),(1,"","bawWAB"),
              (-1,"","baWwAB"),(-1,"","bawWAB")]
    # AB (two annihilators).
    car_identity("two annihilators", common+[
        (-1,"xy","Ww"),(1,"x","WbBw"),(1,"y","WaAw")],
        {"Aa":"x","Bb":"y","Ww":"z"})
    # A is now a creator. x is the reversed kernel.
    car_identity("one creator", common+[
        (-1,"y","WAaw"),(1,"x","WbBw")],
        {"Aa":"x","Bb":"y","Ww":"z"})
    # WEAK E. R,D,F denote the inner, exterior particle and hole fields.
    # Upper case is adjoint. Check uncentered difference, including the scalar.
    terms = [(1,"",a+b) for a in "RDF" for b in "rdf"]+[(-1,"","Rr")]
    terms += [(-1,"","D"+b) for b in "rdf"]+[(-1,"",a+"d") for a in "RF"]
    terms += [(1,"","f"+b) for b in "RF"]+[(1,"","rF"),(-1,"x","")]
    car_identity("down-spin shell increment", terms, {"Ff":"x","Rr":"y","Dd":"z"})


def estimates():
    nu = F(7,16)
    v = nu*(1-nu)
    check(v == F(63,256) and v > F(1,8), "density")
    check(9-4 == 5 and 16**2*4 <= 9*5*25 and 16 <= 3*6, "p_t bounds")
    total = 20*(F(1,8)+F(1,4)+F(7*4,9)+F(25,128))
    check(2*(1+1+4+4) == 20 and total < 81, "dyadic sum")
    print("20 sum p_t^2/t upper bound", total, "< 81")
    K = 512
    check(2*8*2592*4 < K*K and 4*1296*4 < K*K, "window and neighbor")
    check(8*(3**3-2**3) == 152 and 24*6*81 == 108**2, "mixed shells")
    check(2*sum(range(1,5)) == 20 and 20*8*2*6 == 1920, "bandwidth")
    check(8*2*6*8 == 768 and max(152*1920,768*K) < v*2000000, "A2")
    print("PASS A1 and A2 scalar comparisons")
    check(2*6+81 == 93 and K+2 == 514 and 2*514 == 1028, "I1")
    check(152*1920 < 2**19 and 768 < 2**10, "high and residual")
    check(4*(2**10)**2 == 2**22 and 4*2**19 == 2**21, "I3")
    check(12*(2**25+4*2**24) <= 2**31 and 3*6*2**31 <= 2**36, "deep")
    check(8 < 3**2 and F(1,2) < F(3,4)**2 and 3*4**2 < 64, "series")
    check(152*64*2**18 < 2**32 and 16*514 < 4*8*K and 2*152*108 < 2**16, "I.3")
    print("PASS resonant terms")
    f = F(5,512)
    check(2**27 >= 64**2*4 and 4*(2*f-f*f) >= F(1,16), "geometry speed")
    check(f*F(3,4)/3 >= F(1,512) and 2*4 == 8, "curvature")
    check(4*4*2*512 == 2**14 and F(26+2,512) <= F(1,16), "angular grid")
    check((32*512+4)**2 <= 2**30 and F(32,512) == F(1,16), "rectangles")
    check(4*4**2 < 6**4 and 32*2**14+2**26 <= 2**27, "coarea")
    check(max(3*6*93,2**27) <= (2**14)**2, "independent copies")
    check(3**3 <= 8**2 and 3**5 <= 16**2, "compression")
    check(18*6**2*max(6*4,93*8) <= 2**19 and 3**3*2**19 <= 2**26, "local quadratic")
    check(3*2**18+3*2**13+2**14 <= 2**20 and 2**20+2**17 <= 2**21, "commutators")
    check(2*9**6 > 10**6 and 8*2**6 < 3**6 and 15+4 < 32, "Laplace sum")
    check(152*32*8*2**21 <= 2**37 and 768*K < 2**19, "nonresonant terms")
    check((2**37+2**32+2**16+2**19) < 2**38 and 2**38/v < 2**41, "combination")
    print("PASS geometry, compression and final coefficient", 2**41)


if __name__ == "__main__":
    shells()
    estimates()
