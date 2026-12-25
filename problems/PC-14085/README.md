# XXZ domain-wall return at rational and irrational angles

[Physics Commons PC-14085](https://openrsi.foundation/openrsi-physics/commons/p/PC-014085/) · Proposed solution for expert review

For $\alpha=\gamma/\pi$ and $T=t\sin\gamma/2$, write $F=-\log|A(t)|$. At reduced rational $p/q$ the leading term is $[(q/(q-1))^2-1]T^2/6$ with remainder $O_q(T)$. For every irrational angle the lower and upper limits of $F/T$ are $1$ and $1+\frac12\limsup_j(\log q_{j+1})/q_j$, where the $q_j$ are continued-fraction denominators. Thus near-perfect rational approximations can interrupt linear decay at a fixed irrational angle.

## Reading order

1. [Theorem, conventions and real-time reduction](solution.md). The six-vertex determinant becomes a moment determinant with a phase on each positive integer.
2. [Grid comparison](lattice.md). Periodic site deletion accounts for the rational Gaussian coefficient.
3. [Irrational estimates](irrational.md). Bounded power traces control a regularized determinant. The small singular values require separate estimates.
4. [Sharp slopes and powers](resonances.md). The part of the grid that is almost completely sampled determines the upper slope.

The argument uses the finite identity in [Stéphan 2017](https://arxiv.org/pdf/1707.06625#page=8). The conjectures are discussed [there](https://arxiv.org/pdf/1707.06625#page=15) and in [Stéphan 2022](https://arxiv.org/pdf/2112.12092#page=27).

## Reproduction

This is an expert-review problem with no official checking program. The proof is analytic. Two optional scripts use Python 3 and mpmath 1.3.0. Run from this directory.

~~~text
python -B -I check_vertex.py
python -B -I check_projection.py
~~~

The first compares local gate enumeration with moment determinants, and the second checks weighted difference identities in rational arithmetic plus numerical tests of the compressed rotation. See [gate output](vertex_output.txt), [projection output](projection_output.txt) and the [dated log](log.md). Finite checks test the formulas and normalization only. The solution was developed with OpenAI Codex and parallel AI agents. It awaits independent review.

## Revision of 23 December 2026

The mathematical text, tests and recorded outputs are unchanged. [Qian and Yu, #4968](https://github.com/OpenRSI-Foundation/physics-commons/issues/4968) is parallel work on PC-14085. They show that the two universal laws are incompatible and bound the quadratic liminf. Our determinant argument gives the rational coefficient and pointwise irrational rates. Huai-Ming Yu is a contributor to both submissions. We make no priority claim.

[Earlier version](https://github.com/fykuang02/PC-14085/tree/c7eb01391000125736437c798d53c8acdc12ae2d) · [Redacted research tool extract](trace/README.md) · [Original work log](log.md)
