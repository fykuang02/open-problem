# How much can mixing change the subtracted pair signal?

For the exact site-averaged observable defined below, a convex mixture
of states with zero connected signal has
$$
 |Q_{16}| \le \frac{768+48\sqrt{63}}{32\cdot256\cdot159}
             <0.000882122<0.001 .
$$
This includes products of arbitrary fixed-number up-spin and down-spin
states, even when each spin sector is correlated. No energy estimate
or AGP assumption is used. A convex mixture is not a proposed fixed
wave function for [H2](https://openrsi.foundation/openrsi-physics/hubbard-2d/H2/).
The statement is about exact expectations. It gives no confidence
interval for a sampled estimator.

## Observable and hypotheses

The [collection](https://openrsi.foundation/openrsi-physics/hubbard-2d/)
specifies the pair operator and distance cutoff. The referenced
[Chen et al., equations (2)–(3)](https://arxiv.org/pdf/2610.30321#page=3)
describe normal subtraction and averaging over displacement vectors.
For inhomogeneous states we use precisely the site-resolved convention
of [Xiao Huang, #9337](https://github.com/OpenRSI-Foundation/physics-commons/issues/9337),
[pinned definitions](https://github.com/xiaohuang-6/hubbard-2d-h2-paired-vs-stripe-16x16/blob/2d6afec7f3c32e5ffb707a2100e87682354dc603/proof.md#L8-L13).
We make no assumption about how a separate sampling implementation
handles translation averaging. Its order can matter, as discussed below.

Use $V=256$ sites on the periodic $16\times16$ square. Let $D$ here
denote the real symmetric signed adjacency, with entries $+1$ on
horizontal and $-1$ on vertical bonds. Set $M_{xy}=1$ if the squared
minimum-image distance is at least $32$, and zero otherwise. There are
$m=159$ such vectors per site, each counted once. Put
$$
 \Delta_x=\frac1{4\sqrt2}\sum_j D_{xj}
 (c_{x\uparrow}c_{j\downarrow}-c_{x\downarrow}c_{j\uparrow}).
$$
For this note use the index order of #9337,
$G^\sigma_{xy}=\langle c^\dagger_{x\sigma} c_{y\sigma}\rangle$.
We work in the sector of 112 particles of each spin. In particular
there are no spin-changing one-body expectations. Write
$$
 \begin{aligned}
 T_{xy}(A,B)&=A_{xy}(DBD)_{xy}+(AD)_{xy}(DB)_{xy},\\
 N(A,B)&=\frac{\sum_{x,y}M_{xy}[T_{xy}(A,B)+T_{xy}(B,A)]}{32Vm},\\
 Q_{16}(\rho)&=\frac1{Vm}\sum_{x,y}M_{xy}
     \langle\Delta_x^\dagger\Delta_y\rangle_\rho
        -N(G^\uparrow,G^\downarrow).
 \end{aligned}
$$
Both products in $T$ have positive signs. Exchanging the two spins
in the pair annihilator introduces a minus sign that cancels the
exchange sign from the normal contraction. The factor $1/32$ is
$(4\sqrt2)^{-2}$. For a product across spins, reordering the four
fields into two even spin-sector operators gives these same four
products exactly, hence zero signal. Wick factorization within either
spin sector is unnecessary.

## Mixture estimate

Let $\rho=\mathbb E\rho_j$ for an arbitrary probability distribution
over states in the sector. Use centered one-body matrices
$A=G^\uparrow_j-\bar G^\uparrow$ and $B=G^\downarrow_j-\bar G^\downarrow$,
where bars denote ensemble means. The pair expectation is linear and
$N$ is bilinear, so
$$
 Q_{16}(\rho)-\mathbb E Q_{16}(\rho_j)=\mathbb E N(A,B).       \tag{1}
$$
For either spin, $0\le G_j\le I$ by the canonical anticommutation
relations. Thus $C=\mathbb E A^2=\mathbb E (G_j^\uparrow)^2-
(\bar G^\uparrow)^2\le\bar G^\uparrow(I-\bar G^\uparrow)\le I/4$.
The same holds for $B$. For $A$ we obtain
$$
 \begin{aligned}
 \mathbb E\|A\|_F^2 &=\operatorname{Tr}C
   \le112-112^2/256=63,\\
 \mathbb E\|AD\|_F^2 &= \mathbb E\|DA\|_F^2
   =\operatorname{Tr}CD^2\le1024/4=256,\\
 \mathbb E\|DAD\|_F^2 &\le\operatorname{Tr}CD^4\le9216/4=2304 .
 \end{aligned}                                                  \tag{2}
$$
The first bound uses Cauchy–Schwarz on the eigenvalues of the mean.
For the last, in a basis diagonalizing $D$ with eigenvalues $d_i$,
bound each $d_i^2d_k^2|A_{ik}|^2$ by
$(d_i^4+d_k^4)|A_{ik}|^2/2$ and use Hermiticity. The finite traces
and mask count are checked in [check_mask.py](check_mask.py).

Split $M=(J+S)/2$, where $J$ is all ones and $S$ has entries $\pm1$.
With $J$, all four sums in the numerator reduce to
$\operatorname{Tr}(A^T D B D)$ by transposition and cyclicity. This is
an ordinary transpose even for complex matrices. Cauchy–Schwarz on
the entries and ensemble bounds the expected absolute value of each
sum by $\sqrt{\mathbb E\|AD\|_F^2\,\mathbb E\|DB\|_F^2}\le256$.
For $S$, Cauchy–Schwarz directly bounds the two sums of the first
type in $T$ by $\sqrt{63\cdot2304}$ apiece and the other two by
$256$ apiece. Consequently
$$
 \left|Q_{16}(\rho)-\mathbb E Q_{16}(\rho_j)\right|
 \le\frac{4\cdot256+2\sqrt{63\cdot2304}+2\cdot256}{2\cdot32Vm}
 =\frac{768+48\sqrt{63}}{32Vm}.                               \tag{3}
$$

## Two states and translation averaging

For two states with probabilities $w,1-w$, the right side of (1) is
$w(1-w)N(A',B')$ with primes denoting differences of the two spin
matrices. For each difference $-I\le A'\le I$ and
$\operatorname{Tr}[(A')^2]\le224$, since the trace of a product of two
positive matrices is nonnegative. In (2) one can use $224,1024,9216$
respectively for the three squared norms, now without any ensemble
average. The same mask split gives
$$
 |N(A',B')|\le \frac{3072+96\sqrt{224}}{32Vm}
   =\frac{12+\tfrac32\sqrt{14}}{5088}<0.003461574 .
$$
This improves the difference-background coefficient
$(8+3\sqrt{14})/5088$ of
[#9337, revised Theorem 3](https://github.com/xiaohuang-6/hubbard-2d-h2-paired-vs-stripe-16x16/blob/2d6afec7f3c32e5ffb707a2100e87682354dc603/proof.md#L62-L88).
For a coherent superposition the same conclusion on $Q_{16}$ follows
only when the pair and one-body cross contributions vanish or are
separately controlled. We do not bound those contributions here.

If a protocol averages the one-body matrices over simultaneous
translations before forming the products, as in the
[$y$-averaging discussion in #9337](https://github.com/xiaohuang-6/hubbard-2d-h2-paired-vs-stripe-16x16/blob/2d6afec7f3c32e5ffb707a2100e87682354dc603/proof.md#L120-L124),
and retains the same site-averaged raw pair term, the resulting
observable equals $Q_{16}(\mathcal T\rho)$, with $\mathcal T$ the
corresponding convex average of translated states. This follows from
linearity of the one-body matrices and translation invariance of the
raw site average. Apply (3) once to the joint ensemble of components
and translations. The comparison is still to the mean **site-resolved**
signal of the original components, since translating a component
leaves that signal unchanged. In particular the bound for products
across spins still applies, even though a translated mixture of a
product state may have nonzero signal. A fixed-origin estimator for
inhomogeneous states is outside this argument.
