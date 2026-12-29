# PC-4354 H5 · Pair spectra and ordered low-energy states on the plaquette lattice

Partial result for [H5](https://openrsi.foundation/openrsi-physics/hubbard-2d/H5/).
Feng-Yuan Kuang · Huazhong University of Science and Technology

The fixed-link long-range order problem for exact ground states remains
open. We derive spectral and variational consequences of the existing
finite-block theorem for the original hopping geometry, without an
effective-Hamiltonian approximation.

## Results

Fix the intra-plaquette hopping to one and
$U=13173519889/5000000000=2.6347039778$. The inter-plaquette hopping
is $s>0$. The square torus has even side $M$ in plaquettes, $V=M^2$
plaquettes and $4V$ sites. Each spin count is $N_0=3V/2$ except when
explicitly shifted. Write $E$ for the canonical ground energy.
Take any **fixed** $0<a<2$, and put

$$
 \ell=\lfloor s^{-a}\rfloor,\qquad m=\ell^2,\qquad
 \epsilon=\frac{s^2}{m}\asymp s^{2+2a}.
$$

Constants $c,C$ are strictly positive, can change from line to line,
and may depend on $a$. Results hold for all sufficiently small $s>0$
and all sufficiently large even $M$ at that $s$. In particular we
do not shrink $s$ at a fixed volume. A time statement uses $\hbar=1$.

### Exact ground states and sector minima

* [Pair addition and removal](TOWER.md). Let $E(p)$ denote the ground
  energy with $p$ particles of each spin. For all $1\le j\le cV$,
  $E(N_0+j)+E(N_0-j)-2E\le Cs^2(j/m+j^2/V)$.
  The $j=1$ upper bound is $O(\epsilon)$. The same proof controls
  each sign after subtracting a common slope. At total density 3
  electrons per plaquette the width of the supporting interval for
  the balanced thermodynamic energy is at most $C\epsilon$.
  No positivity of the finite-volume second difference is assumed.
* [Pair spectrum](SPECTRUM.md). From every exact ground vector, both
  physical d-wave pair probes have a positive integrated weight bounded
  below independently of $s$ in the simultaneous region
  $|q|_\infty\le C/\ell$, $|\omega|\le C\epsilon$.
  Frequencies are measured relative to the energy for adding or
  removing two particles at any supporting chemical potential.
  A translation-averaged block autocorrelation retains a positive real
  part up to times $c/\epsilon$ with this frequency convention.
* [Neutral excitations](NEUTRAL.md). In the original sector at least
  $cV/m$ levels, counted with multiplicity, lie within **total**
  energy $Cs^2/\ell$ of $E$. Centered local charge probes of each ground
  vector reach a space of at least this order of dimension in the window.

### Ordered states of the unmodified Hamiltonian

For these statements take $1\le a<2$.

* [Phase alignment](ALIGNMENT.md) gives a real state in the exact
  sector, spectrally supported on $[E,E+C\epsilon V]$, with the
  normalized global pair density bounded below by a fixed positive
  constant. The proof includes count restoration and an application to
  an added pairing interaction.
* [Simultaneous long-distance bounds](DISTANCE.md) give a space of
  dimension at least $\exp(cV/m)$ in the same interval. Every unit
  vector in it has $\operatorname{Re}\langle B_i^\dagger B_j\rangle
  \ge c$ for **every** pair with torus sup distance at least $m$
  plaquettes. The mean square of every convex combination of the $B_i$
  is also at least $c$. Both bounds persist under the original dynamics
  for $|t|\le c\ell/s^2$.
* [Momentum projection](MOMENTUM.md) and a [common spectral filter](NARROW.md)
  retain all these bounds on an exponentially large subspace for
  **each prescribed total plaquette momentum separately**, in a
  single interval of width $Cs^2/\ell$ inside the preceding energy
  band. Its center is not known to be close to $E$ in total energy.

For example, choosing $a=2-\delta/2$, $0<\delta\le2$, gives
$\epsilon=O_\delta(s^{6-\delta})$. This does not include $\delta=0$.
None of the ordered spaces is asserted to be invariant under $H$.
The allowed energy excess **per plaquette** is small but positive at
fixed $s$. The exact spectral weight bound also allows its mass to
miss the single momentum $q=0$. These are the two outstanding gaps to
the [fixed-link target](https://openrsi.foundation/openrsi-physics/hubbard-2d/H5/).

## Model and external input

Write $N_i$ for the number on plaquette $i$, $N=\sum_i N_i$,
$H_{0,i}$ for the repulsive Hubbard model on that open $2\times2$
square, and $h_e$ for minus the hopping sum across a plaquette edge
(two site bonds, both spins and both directions). Then

$$
 H=\sum_i H_{0,i}+s\sum_e h_e .
$$

The physical pair annihilator $B_i$ sums the four internal bond
singlet annihilators with horizontal sign $+1$ and vertical sign $-1$.
Each singlet is $(c_{x\uparrow}c_{y\downarrow}-
c_{x\downarrow}c_{y\uparrow})/\sqrt2$. It lowers both spin counts by
one. Thus $\|B_i\|\le16/(2\sqrt2)<8$. Set $W=\sum_i B_i$.
The target density is $\langle W^\dagger W\rangle/V^2$.

Our **external mathematical input** is
[PlaqFour.Fin2.range_below, lines 81242–81274](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H05-plaquette-order-to-range/Solution.lean#L81242-L81274)
in the official H05 project, with the [definitions](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H05-plaquette-order-to-range/Hubbard.lean)
and [proof notes](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H05-plaquette-order-to-range/NOTES.md).
That theorem is used as published. We checked the source statement,
not a fresh compilation of the Lean project. The exact source of
Solution.lean read for this draft was 8,072,855 bytes, SHA-256
`3d43aa5b003ec3c50cd688e6ff03a3f7327eac34e56ab75f679d94a55d8c02c8`.

Here is the normalization check. In the Lean conventions an integer
index $r$ gives site side $4(r+1)=2M$, and
`quarterDoped` gives $6(r+1)^2=3V/2$ particles of each spin.
`plaquettePair` sums directed bonds with no singlet normalization,
so it equals $2\sqrt2 B_i$. The denominator for
`blockPairDensity` is $8V\ell^4$ and that for
`plaquettePairDensity` is $8V^2$. Thus if $\rho$ is the
translation average of **any** canonical ground vector, the theorem gives

$$
 \left\langle T_R^\dagger T_R\right\rangle_\rho\ge c,\qquad
 T_R=\frac1{\ell^2}\sum_{i\in R} B_i,\qquad
 1\le\ell\le s^{-a} .
 \tag{B}
$$

Here $R$ is an $\ell$-square, and the estimate after averaging is
uniform in its position. We only use the averaged bound. The statement
for real ground vectors suffices for complex vectors because the
Hamiltonian and the averaged square are real symmetric matrices. Real
and imaginary parts of a complex ground vector are real ground
vectors after normalization whenever nonzero. The source theorem
takes any real $a\in(0,2)$, although the separately named milestone
specifies a single rational exponent close to two.

## Reduction to two cell levels with a controlled error

[The integer certificate](CELL.md) gives a two-dimensional kernel of
$K_i=H_{0,i}-\mu_0 N_i-e_0 I$, with projection $P_i$ onto
$g_2,g_4$ in spin sectors $(1,1),(2,2)$. Write $Q_i=1-P_i$.
It gives $K_i\ge\delta_{\rm cell}Q_i$,
$\delta_{\rm cell}>0.01954657$, and

$$
 D_i=P_iB_iP_i=\beta S_i^-,\quad
 S_i^-=|g_2\rangle_i\langle g_4|,\quad S_i^+=(S_i^-)^\dagger,\quad
 1.892170490<|\beta|<1.892170494 .
$$

If $P_i L P_i=0$ then $L=Q_i L+P_i L Q_i$, hence
$|\langle L\rangle|\le2\|L\|\sqrt{\langle Q_i\rangle}$.
This applies to every weak edge and to its individual hopping monomials,
which are odd under parity at either endpoint. Put
$p=V^{-1}\sum_i\langle Q_i\rangle$. Since $\|h_e\|\le8$, summing
over the two forward edges per cell and applying Cauchy-Schwarz gives
$\sum_e|\langle h_e\rangle|\le32V\sqrt p$. A product of half $g_2$
and half $g_4$ has the exact counts and zero hopping expectation
between cells. Comparing a ground state with that product yields

$$
 \delta_{\rm cell}p\le32s\sqrt p,\qquad
 p\le (32s/\delta_{\rm cell})^2 .
 \tag{P}
$$

In $\rho$ each individual defect probability equals $p$.
For either sign put $B_i^-=B_i,B_i^+=B_i^\dagger$ and
$F_i=B_i^\sigma-P_i B_i^\sigma P_i$. For $i\ne j$,
$P_i F_i^\dagger F_j P_i=0$, since the disjoint operators are even.
Each off-diagonal expectation is consequently $O(s)$.
Bounding the diagonal directly gives

$$
 \left\langle\left|\frac1m\sum_{i\in R} F_i\right|^2\right\rangle_\rho
 \le C(s+1/m), \qquad |L|^2=L^\dagger L .
 \tag{R}
$$

Here and below $m=\ell^2$ also when a smaller allowed $\ell$ is used.
By the triangle inequality in the input state norm, (B) and (R)
give the same positive lower bound up to a fixed factor for the
projected minus sign for all $\ell\ge\ell_0$ and small $s$.
The two orders of the projected product differ by a commutator of
norm at most $|\beta|^2/m$. After dividing by $|\beta|^2$ and
increasing $\ell_0$, **both signs** obey

$$
 V^{-1}\sum_x\left\|\frac1m\sum_{i\in R+x} S_i^\sigma\Omega\right\|^2
 \ge b_0>0
 \tag{S}
$$

for every canonical ground vector $\Omega$. These are precisely the
inputs (1) of [TOWER.md](TOWER.md). The reduction does not replace
the full lattice Hamiltonian by its compression.

## Reproduction and context

Run the following commands here with standard Python 3.10 or later.

```text
python -IBSO verify_cell.py
python -IBSO audit_cell.py
python -IBSO check_identities.py
```

[Check log](check_output.txt) · [Explanation of both integer computations](CELL.md) ·
[Work log](log.md) · [Redacted research excerpts](trace/session.jsonl) ·
[Manifest](trace/manifest.json).

The first two programs verify the isolated cell spectrum and the
singlet matrix element. The [third](check_identities.py) expands
three noncommutative identities in the sector-shift argument over the
integers and checks the marker geometry for two finite examples.
The many-body arguments are analytic and have not been formalized.

The physical motivation for the doublet comes from
[Yao, Tsai and Kivelson](https://arxiv.org/abs/0706.0761).
[Xiao Huang, #10299](https://github.com/OpenRSI-Foundation/physics-commons/issues/10299)
reports certified plaquette enclosures among other results. We compute
the cell input directly and do not use its numerical XXZ estimates.
The links between order, nearby charge sectors and low excitations
are related to [Koma and Tasaki](https://arxiv.org/abs/cond-mat/9708132),
[Tasaki](https://arxiv.org/abs/1807.05847) and
[Tasaki and Watanabe](https://arxiv.org/abs/2105.10692).
Here the available input is order only on finite blocks. The
normalization over many such blocks, the parity gain on weak links,
and the count correction are needed to keep the displayed scales.
Methods for exact counts and narrow energy windows also build on our
earlier [H7](../H7/README.md), [H14](../H14/README.md) and
[H15](../H15/README.md) work where applicable.
