# The finite-width coefficient of weakly aligning dimers

**[2027-01-02 · Plane input and uniformity](review-18352/README.md)** · [Reproduction record](review-18352/log.md)

The note separates the GMT plane input from the complex interpolation and finite-cylinder estimates. Both finite checks were reproduced. The bulk beta function cancellation remains an external input.

Candidate solution to [Physics Commons PC-12303](https://openrsi.foundation/openrsi-physics/commons/p/PC-012303/). For even circumference, free ends and sufficiently small real coupling, the proposed value is $\pi/6$ for log partition function per site. We retain the microscopic unit of length on both axes.

## Proof guide

Start with [the theorem and assembly of the proof](solution.md). There are two logically separate estimates.

* [Flux projection](flux.md) identifies the free-end Taylor coefficients and evaluates the free pressure. [The uniform disk](uniform.md) proves a uniform bound on the scaled pressure difference by periodizing the plane flow. The [plane argument](plane.md) constructs analytic control from a real-coupling bound of Giuliani, Mastropietro and Toninelli by prescribing the quartic coefficient at each step. The real running-coupling bound is an external input. No shape-uniform interacting transfer matrix gap is assumed.
* [Fixed-order matching](matching.md) compares two circumferences to the same auxiliary interaction. [The evaluation of the current diagrams](currents.md) proves that every nonconstant Taylor coefficient of the scaled difference tends to zero. The auxiliary range depends on the order. This is why the uniform disk for the original model is important.

The intended conclusion concerns one infinite-length cylinder coefficient. It does not give the full partition function on finite-aspect-ratio tori, the critical endpoint of the liquid phase or the general height-field boundary problem.

## Context and sources

The relation between the central charge and the interacting dimer pressure is raised by [Giuliani, Mastropietro and Toninelli, Haldane relation for interacting dimers, p. 9](https://arxiv.org/pdf/1612.01274#page=9) and [Giuliani, Scaling limits and universality of Ising and dimer models, Section 5](https://arxiv.org/pdf/2110.09372#page=23). The free model was studied in [Papoyan, Exact finite-size corrections in the dimer model on a cylinder](https://arxiv.org/pdf/2407.19255). [Alet and collaborators](https://arxiv.org/pdf/cond-mat/0607747) give numerical and theoretical evidence for the liquid phase. See also [Wilkins and Powell](https://doi.org/10.1103/PhysRevE.107.054126) for a field theory derivation.

The principal external estimate is [Height fluctuations in interacting dimers, Proposition 10, (6.78)](https://arxiv.org/pdf/1406.7710#page=65) restricted to real positive coupling. Its (6.82) motivates the current comparison. The finite-volume treatment is also informed by [Non-integrable dimers, Appendices B and C](https://arxiv.org/pdf/1904.07526#page=69). See [the plane argument](plane.md) and [the torus estimate](uniform.md) for the input and the deductions. We have not independently reconstructed the upstream proof of vanishing of the bulk beta function.

## Two reproducible checks

Run the following from the material directory, with assertions enabled.

```text
python -I -B sectors.py
python -I -B diagnostic.py
```

* [sectors.py](sectors.py) uses only the standard library. Compare with [sectors.txt](sectors.txt). On each of four small tori it enumerates perfect matchings, calculates the complex Pfaffian phases modulo four, checks the sign of every zero-flux term and checks the full run polynomial for each matching, including cyclic runs. In particular the $6\times6$ case has 90,176 matchings, 64,620 of which have zero vertical flux.
* [diagnostic.py](diagnostic.py) uses Python 3.11 or newer and NumPy. Compare with [diagnostic.txt](diagnostic.txt) allowing for floating-point variation. It compares integer free-end counts and raw moments to a Wick calculation on an infinite cylinder. It then reports estimates based on adjacent even circumferences for the free pressure and the first **two derivatives** at zero. For the second derivative it separately bounds the omitted vertical tail. These tests address finite identities and low orders only.

As an independent check on the first derivative let $h$ be the horizontal edge probability in the free cylinder and $v=1/2-h$ its vertical counterpart. The free inverse kernel gives
$$
 h=\frac1L\sum_{0<k<\pi,\ k=(2j+1)\pi/L}
       \frac{\sin k}{\sqrt{1+\sin^2 k}}
    =\frac14+\frac{\pi}{6L^2}+O(L^{-4}).
$$
One can also differentiate the free determinant with horizontal edge weight $t$ in place of one. The derivative with respect to $\log t$ at $t=1$ gives the sum above. The midpoint rule with its first endpoint correction gives the expansion, using integral $\pi/2$ and endpoint derivatives $1,-1$. By Wick's rule either orientation of a flippable pair has probability $h^2+v^2$. Therefore
$$
 f'_L(0)=2(h^2+v^2)=\frac14+\frac{\pi^2}{9L^4}+O(L^{-6}).
$$
In particular a small nonzero difference between adjacent widths in this column is expected even in the absence of an interaction correction to the $L^{-2}$ coefficient.

See the [dated work log](log.md) for the sequence of derivations and checks.

## Revision of 23 December 2026

[Plane recursion](plane.md) §§1–2 specifies the zero-mass input and gives the weighted-space proof of the multi-step contraction. [Uniform estimate](uniform.md) §§1, 2 and 5 specify both cutoffs, the first three integrations, the normalization and the comparison with GMT. The programs and recorded outputs are unchanged.

[Earlier version](https://github.com/fykuang02/PC-12303/tree/a920e1a5af093dab52d6cc3dbd3d780ac270d9a9) · [Redacted research tool extract](trace/README.md) · [Original work log](log.md)
