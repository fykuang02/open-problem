"""Finite inequalities for BCS.md. No numerical quadrature or floating point."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def main():
    arcs = run_path(str(Path(__file__).resolve().with_name("verify_h18.py")))
    # Recompute using the certified geometric, elliptic and tail constants.
    mass = Q(".144") / (4 * arcs["pi_hi"]**2 * Q(".505"))
    margin = 2*Q(".3300") - Q(".2212") - Q(".2960") - 4*Q(".000021")
    check(mass == arcs["mass"] and margin == arcs["margin"], "arc inputs")
    c = Q(".00103")
    check(mass > Q(".0072") and margin*mass > c, "uniform patch mass")
    check(c * 971 > 1, "exponent coefficient")
    r = Q("0.0001")
    check(Q("-.249") - r > Q("-.250") and Q("-.225") + r < Q("-.224"),
          "free shell lies inside the allowed energies")
    check((Q(".528")-Q(".477")) / 2 < Q(".144"), "opposite arcs")
    print("PASS cross-shell margin and exponent coefficient 971")

    exp_partial = arcs["exp_partial"]
    check(exp_partial(Q(1), 2) > 2, "2/e < 1 and exp(-2)/10 < 1/20")
    check(4*Q(".2212") + 2/(exp_partial(Q(20), 45)*(r/20)) < 1,
          "normal free energy tail")
    check(6*mass - Q(1, 100) > Q(".03"), "condensation energy")
    print("PASS normal-state thermal correction and 0.03 condensation coefficient")

    check(exp_partial(Q("1.5"), 5) > 4, "log(4) + 1/2 < 2")
    check(20 < arcs["pi_lo"]**3, "integrated Lindhard bound")
    print("PASS integrated one-spin Lindhard norm less than one")


if __name__ == "__main__":
    main()
