# Exact regression checks

Run from this directory with Python 3.10 or later, using only the standard library.

```powershell
python -I -B -OO harmonic.py
python -I -B -OO currents.py
python -I -B -OO verify.py
```

All three scripts raise on a failed check even with Python optimization enabled. They use integer and rational arithmetic. The optional exploratory program probe.py originally used SymPy, and is unnecessary to reproduce any check.

## Scope

* [harmonic.py](harmonic.py) expands the crossed-channel radial coordinate and angle in $\mathbb Q[d,p,L,\sqrt2,X,Y]/((\sqrt2)^2-2,X^3,Y^3)$. Unlike the trigonometric derivation in [Fourfold](fourfold.md), this checks the rational and square-root expressions directly. The polynomial equality is symbolic in all three variables. It checks the individual Legendre terms, the vacuum term and the total, and rejects an altered square sign and an incorrect angle formula. All sixteen sign orbits are evaluated for the double-reflection identity, including whether a single antipodal product would suffice as an absolute-value filter.
* [currents.py](currents.py) enumerates every labeled edge coloring for totals of at most seven copies on four vertices with multiplicities at most two and all degrees odd. It verifies all three meeting counts, the squared-count inequality, and equality of the observation scores for every observation site. The stronger claim obtained by replacing a sum by a maximum fails on this family. Separately it evaluates exact current probabilities on the complete graph with coupling $\log 2$. Each bond is empty, odd or positive even, with unnormalized weights $1,3/4,1/4$ obtained by summing the exponential series. Hence the second test uses no truncation. It checks one-visit and two-visit formulas including all repeated labels, the averaged deletion loss and the exterior-vacuum Cauchy bound.
* [verify.py](verify.py) checks mixed derivative moments through total degree 14, their first two failures at total degree 15, the one-variable obstruction at degree 14 and binomial identities for cone compression. Its spectral contrast and four-copy checks pertain to the earlier single-plane route described in [the log](log.md). They are retained for provenance. They are unnecessary for the main theorem.

Observed output on 30 December 2026 local time follows.

```text
fourth harmonic 18 symbolic coefficients, 3 Legendre terms, 2 mutations rejected
antipodal fold 5 types, 4 wrong sign detections
labeled totals 62 allocations 290096 nonzero score cases 59 wrong stronger inequality rejected 21
ordered visit tests 256 strict two-visit corrections 256 strict exterior Cauchy cases 24
spectral contrast 60 opposite signs rejected 36
mixed exact through degree 14 680 degree 15 failures [(1, 14, 0), (14, 1, 0)]
one-variable degree 14 obstruction True
binomial cone identities 120
four reflected copies 256 two-copy errors 128
```

These checks cannot verify the existence of (C), the external theorems, control of limits, density statements, or the infinite-dimensional operator arguments. The proofs of those implications are mathematical. No finite calculation here estimates a physical exponent.
