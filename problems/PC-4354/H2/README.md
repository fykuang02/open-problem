# H2 · Energy bounds for number-projected pairs and correlated trial states

**Partial result for [PC-4354, H2](https://openrsi.foundation/openrsi-physics/hubbard-2d/H2/), 29 December 2026.**

[Recorded output](check_output.txt) · [Research log](log.md) · [Selected AI session excerpts](trace/session.jsonl) · [Redaction manifest](trace/manifest.json)

On the periodic $16\times16$ square take nearest-neighbor hopping
$t=1$, $U=8$ and 224 electrons. Write $E$ for total energy and $V=256$.
The [collection](https://openrsi.foundation/openrsi-physics/hubbard-2d/)
asks for one fixed wave function whose per-site energy plus three
standard errors is below $-0.7601$ and whose connected annulus signal
$Q_{16}$ minus three standard errors is at least $0.001$, both on fresh
samples. We prove **exact expectation bounds** for several families.
The energy test alone rules them out as candidates at the level of
true means. No sampling guarantee or unrestricted impossibility is claimed.

## Results

| Trial class | Strict lower bound on $E/V$ | Proof |
|---|---:|---|
| Slater determinant or a Gaussian with mean number 224 | $-0.701758$ | [One-body estimate](WICK.md) |
| One total-number projection of a pure Gaussian, including a general antisymmetrized geminal power (AGP) | $-0.707538$ | [Pair structure](AGP.md), [overlap estimate](TEN.md) |
| Product of at most ten independently number-projected pair factors on orthogonal mode spaces | $-0.759006$ | [Ten factors](TEN.md) |
| Arbitrary coherent sum of two 224-electron Slater determinants | $-0.733008$ | [Two determinants](TWO.md) |
| Arbitrary correlations on at most 42 active spin orbitals, all others full or empty | $-0.760025$ | [Active space](ACTIVE.md), [compression](COMPRESSION.md), [joint cubic bound](CUBIC.md) |

The energy results allow unrestricted spin mixing, nonuniform
orbitals and complex coefficients, with no requirement of a particular
pair symmetry. Each listed bound holds on the closure of its class and
for convex mixtures of its members by linearity and the strict margin
in the certificate. In the two-determinant row, even the relative
phase and the overlap are unrestricted.

An individual paired factor means a power of a fixed pair creation
operator. Its orbital space can be extensive. Ten factors means ten
**independent pair powers**, each with its own fixed number, possibly
with additional full and vacant spectators. It does not mean ten pairs
of electrons. Arbitrary coherent sums of paired states, additional
spin projection of a spin-mixing state, nonorthogonal products and
Jastrow or Gutzwiller correlators need separate arguments. A state
obtained by imaginary-time evolution need not retain its input form.

A state meeting the exact energy threshold must have **at least 43
fractionally occupied natural spin orbitals**. The [active-space
argument](ACTIVE.md) also gives a continuous necessary condition
$(\sum_i\sqrt{p_i(1-p_i)})^2/\sum_i p_i(1-p_i)>28.54$
on the natural occupations. For example a circuit starting from a
determinant with arbitrary number-conserving one-body transformations
must use at least eleven number-conserving two-mode filters if those
are its only other operations. These are necessary conditions only.

## How the estimates fit together

Let $G$ be the one-body density matrix, $R=\operatorname{Tr}G(I-G)$,
$T=\operatorname{Tr}G\Theta G\Theta^{-1}$ with $\Theta$ spin time
reversal times the sublattice sign, and
$\delta=\sum_x\det G_x-\sum_x\langle n_{x\uparrow}n_{x\downarrow}\rangle$.
The central [square completion](WICK.md) gives
$$
 E\ge VB(h,b;7/8)+h(R+T)-8\delta .
$$
In particular the target requires $\delta>1.8669+1.90466341(R+T)/8$.
A [single AGP](AGP.md) has $\delta\le\min(1,\sqrt R)/2$, sharp for
$0\le R\le1$. Keeping the time-reversed overlap yields first the
[nine-factor estimate](OVERLAP.md), then [ten factors](TEN.md).
For two determinants we construct a mixture with the same one-body
matrix at a cost of at most one expected double occupancy in total.
For arbitrary active-space correlations, compressing two particle
and hole Gram estimates and bounding a cubic trace gives the last row.

The bounds can also be combined. Take a product on mutually orthogonal
orbital spaces of $m$ AGPs, an arbitrary fixed-number factor on $r$
active modes and optionally one coherent two-determinant factor
($j=1$ if present and $0$ otherwise), plus frozen orbitals. For the
two-determinant factor its two occupied spaces must admit the completion
used in [TWO.md](TWO.md) within its allotted subspace, allowing vacant
spectators. Then
$$
             1.464m+0.354r+8j\le 14.88
       \quad\Longrightarrow\quad E/V>-0.7601 .
$$
First replace the two-determinant factor by its common product ensemble.
The one-body matrix is unchanged so all cross contributions are preserved.
Use the [additivity argument](ACTIVE.md) on each component. Apply the
bounds [for each AGP](TEN.md) and [for the active factor](CUBIC.md)
with $h=1.91741331\ge1.911$. The remaining $R,T$ contributions are
nonnegative. [The last arithmetic check](check_two.py) compares
$B(h,b;7/8)-14.88/V$ with the target. The condition includes, for
example, one unrestricted paired power together with a separate
37-mode correlated factor.

## A separate restriction on the connected signal

At fixed $112+112$ spin counts with the site-resolved convention of
[Xiao Huang, #9337](https://github.com/OpenRSI-Foundation/physics-commons/issues/9337),
the [mixture bound](MIXTURE.md) is
$$
 \left|Q_{16}(\mathbb E\rho_j)-\mathbb E Q_{16}(\rho_j)\right|
 \le (768+48\sqrt{63})/(32\cdot256\cdot159)<0.000882122 .
$$
Thus classically mixing components with zero connected signal cannot
give the required signal. This result accounts for the nonlinearity
of the background subtraction. It does not estimate a general
coherent cross term or an inhomogeneous fixed-origin observable.

## Relation to prior work

The [accepted H2 entry](https://github.com/OpenRSI-Foundation/physics-commons/issues/9337)
gives, among other results, a [grand-canonical BCS calculation and a
mixing identity](https://github.com/xiaohuang-6/hubbard-2d-h2-paired-vs-stripe-16x16/blob/2d6afec7f3c32e5ffb707a2100e87682354dc603/proof.md#L45-L88).
A total-number projection generally changes the Wick contractions.
Here the finite-volume interaction bound is proved directly after
that projection. The coherent two-determinant result is an energy
estimate for a particular class of superpositions. The separate
mixture calculation sharpens the bound for the nonlinear subtraction.
The energy statements neither use a measured stripe energy nor
constrain all the correlated trials in that entry.

For standard AGP density matrices see
[Khamoshi, Henderson and Scuseria](https://arxiv.org/abs/1909.06345).
For the distinction between number projection and further correlations
see [Henderson and Scuseria](https://arxiv.org/abs/2007.03671).
[WICK.md](WICK.md) relates the spin field to the Hartree-Fock method
of [Bach, Lieb and Solovej](https://arxiv.org/abs/cond-mat/9312044).
No thermodynamic equivalence or assumed ground state is used.

## Verification

Run from this directory with Python 3.10 or later, standard library only.

~~~console
python -B verify_all.py
python -B -O verify_all.py
~~~

| Check | Scope |
|---|---|
| [Energy](check_energy.py) | Nested radical enclosures, 256 hopping modes and rational weights |
| [Pairs](check_pairs.py) | Nine small Fock cases, including complex rotations, frozen orbitals and sharp examples |
| [Nine](check_overlap.py) and [independent check](audit_overlap.py) | 14,875 and 5,371 boxes for the first overlap bound |
| [Ten](check_ten.py) and [independent check](audit_ten.py) | 15,229 and 5,443 boxes, including both choices at cap changes |
| [Compression](check_compression.py) and [cubic bound](check_cubic.py) | 2,098,176 and 8,390,656 unordered cell pairs respectively |
| [Independent compression check](audit_compression.py) | Local fermionic algebra, Bernstein coefficients and adaptive rational enclosures for both bounds |
| [Two determinants](check_two.py) | 72 rational marginal comparisons and energy thresholds |
| [Annulus](check_mask.py) | Mask count, signed hopping traces and strict rational comparisons |

The programs certify the finite inequalities and exercise small
algebraic examples. The general operator proofs are in the linked
notes. No program searches the 224-electron Hilbert space or samples
a candidate. The unresolved constructive step is to combine sufficiently
strong non-Gaussian correlations with a connected signal at long distance
in the **same** reproducible state.
