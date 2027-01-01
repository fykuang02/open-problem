# PC-141 · YM-R11 · Exponential Peter–Weyl compression size and stronger two-cube obstructions for Wilson SU(2)

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted partial result

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [Block](https://openrsi.foundation/openrsi-physics/yang-mills/YM-R11/)

## Size of a basis truncation at the target coupling

Use the defining four-dimensional $SU(2)$ Wilson transfer with exponent $b\sum_p\operatorname{Tr}U_p$ and $b=10$ (half-trace coupling 20). For a periodic spatial cube of side $L\ge4$, put $V=L^3$ and $E=3V$. A label vector lists one integer $a_e$ for every link, with spin $a_e/2$. A physical block contains all gauge-invariant states with those labels.

**Theorem.** The minimum number of label vectors needed to retain a fixed fraction $0<c<1$ of the leading Gram eigenvalue grows as $\exp(\Theta(E))$. The same order holds for retaining that fraction of the squared Gram vacuum norm.

1. [Lower bound](gaussian.md). Any subspace supported on $m$ parity patterns of the link labels retains at most $m e^{-0.0804 E}$ of either quantity. Hence even arbitrary selections of complete blocks require at least $c e^{0.0804 E}$ vectors of labels. For the physical rank of a union of blocks count only nonempty blocks. The restriction to coordinate sectors matters. An arbitrary rank-one subspace can contain the vacuum.
2. [Construction](budget.md). Keep the blocks satisfying
$$
 \sum_e\lfloor100\sqrt{484+(a_e+1)^2}\rfloor\le2376E.
$$
This needs at most $19^E$ label vectors, with physical dimension at most $2E\,820^{2V+1}$. It loses at most $\eta=(10/11)^{E/4}< e^{-E/42}$ of either quantity. Every ordered eigenvalue has absolute error at most $\eta\lambda_0$, where $\lambda_0$ is the true vacuum eigenvalue. The error of the ratio of the first excited eigenvalue to the leading one is at most $\eta$. A rational generalized eigenproblem increases the ratio error allowance by $2^{-E}$.

The two exponential constants do not match. A uniform upper bound below one for the retained eigenvalue ratio at all large volumes would now suffice, but that estimate remains open. The lower bound on size uses the vacuum. It does not preclude a useful estimate of a ratio in a smaller space if both levels suffer a common loss.

## A second consequence for a finite-size gap test

[Short paths and the flux spectrum](short.md) gives $Q_{16}(b)\le0.94651595$ for $b\ge10$ and $Q_{24}(b)\le0.96887988$ for $b\ge14.85$, with $Q_N=Z_{2N}/Z_N^{16}$ on periodic four-cubes. This uses an additional contraction for two distinct paths whose common links all carry noise. It rules out the indicated sides for the cited sufficient tests on their respective coupling ranges. The target case $Q_{24}(10)$ is undecided. These estimates do not establish or disprove a volume-uniform gap or a continuum mass gap.

## Relation to earlier work

* [Titov #4310](https://github.com/OpenRSI-Foundation/physics-commons/issues/4310) supplies a relative transfer comparison and two-cube criterion. [He #5945](https://github.com/OpenRSI-Foundation/physics-commons/issues/5945), [Titov #6372](https://github.com/OpenRSI-Foundation/physics-commons/issues/6372), [#7187](https://github.com/OpenRSI-Foundation/physics-commons/issues/7187) and [#8986](https://github.com/OpenRSI-Foundation/physics-commons/issues/8986) treat a common hard cutoff on each link. Here the cost is shared across all links. The lower estimate allows any selection of label vectors.
* [#12640](https://github.com/OpenRSI-Foundation/physics-commons/issues/12640) and [He #15427](https://github.com/OpenRSI-Foundation/physics-commons/issues/15427) develop Gaussian estimates, flux tests and obstructions. We adapt the Gaussian factorization to a parity deformation and use the open-path and inverse-moment estimates for the short-distance calculation. [#4736](https://github.com/OpenRSI-Foundation/physics-commons/issues/4736) supplies the one-face comparison.

## Reproduction

Run the following in this directory with Python 3.10 or newer and the standard library.

~~~sh
python -I -B verify.py
~~~

Compare with [the complete output](check_output.txt). The component scripts [budget.py](budget.py), [gaussian.py](gaussian.py) and [short.py](short.py) use rational bounds. The first two sums in the budget check use the first 79 dimensions and geometric tails following from $h(d)\ge100d-2376$. Exponentials are bounded by a Taylor estimate at one 128th of the argument and powering after upward rounding. The [research log](log.md) records the development. These are finite checks of inequalities. No numerical diagonalization of the large transfer and no computer verification of the analytical arguments is claimed.
