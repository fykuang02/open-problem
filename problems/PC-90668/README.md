# PC-90668 · A weak-anisotropy upper envelope and a certified interacting point estimate

**Partial result.** In the normalization and order of limits in the question my bounds are
$$
 D(1/2)<0.079815,\qquad
 D(\Delta)\le \frac18-\frac{\Delta^2}{40}
 \left(\sqrt{1+\frac{5}{2\Delta^2}}-1\right)\quad(0<|\Delta|\le1).
 \tag{1}
$$
The first is a finite integer norm certificate. The second is analytic. In particular the loss from the free value is at least $|\Delta|/\sqrt{640}-O(\Delta^2)$, so even a continuous interpolation cannot be differentiable at zero. I do not prove a jump or equality with the [Prosen–Ilievski lower bound](https://arxiv.org/abs/1306.4498). At $1/2$ the remaining interval is about $0.00651$ wide.

The free degeneracies in [Mierzejewski, Herbrych and Prelovšek](https://arxiv.org/abs/2102.07467) motivate the test. I keep a **positive width** of two-particle total momenta across the free resonance. This gives a thermodynamic Hilbert norm estimate at each fixed anisotropy. Merely retaining exact degeneracies of a finite ring would not justify this order of limits.

## 1. Current projection

For centered local translation sums use the infinite-temperature Hilbert norm per site. The inner product of two densities is the sum over translates of their tracial inner product. Distinct Pauli words trimmed at both ends are orthonormal, with translates identified. Finite-time dynamics acts by a strongly continuous unitary group on the completion. Indeed finite-range [Lieb–Robinson bounds](https://arxiv.org/abs/math-ph/0603064) allow truncation with exponential tails, and the per-site norm of a centered length-$r$ density is bounded by $\sqrt{2r}$ times its operator norm. The finite-time thermodynamic correlation thus agrees with this Hilbert inner product. Let $D_0,D_1$ be $i[H,\cdot]$ for the planar and unit longitudinal terms respectively, $G=D_0+\Delta D_1$, $j$ the specified current. By the mean ergodic theorem $D(\Delta)=\|\Pi_{\ker G}j\|^2$, so for any local sum $A$,
$$
 D(\Delta)\le\|j-GA\|^2,\qquad
 \frac18-D(\Delta)\ge \frac{|\langle Gj,A\rangle|^2}{\|GA\|^2}. \tag{2}
$$
Use the second formula only for nonzero denominator. Here $D_0j=0$ and $F=D_1j$ has squared norm $1/16$. In a spin configuration a current hop needs an unlike bond and has modulus $1/2$. The longitudinal energy change is the difference of the two exterior occupations up to sign, with mean square $1/2$. Different bonds produce different transitions.

## 2. A family of quartic witnesses

Jordan–Wigner on the line gives free dispersion $\cos k$, current eigenvalue $\pm\sin k$ up to a common convention, and perturbation $\sum_x(n_x-1/2)(n_{x+1}-1/2)$. Use Wick ordering at the tracial state, with a repeated creation and annihilation site giving centered occupation after reordering. Wick degree four is the span of four-distinct-Majorana monomials. The force is entirely degree four. In this paragraph all formulas are for finite-range translation sums. They can be evaluated on auxiliary periodic fermions of increasing length since the normalized tracial products of the fixed words agree in the limit, without using a time limit on those rings.

Use outgoing momenta $P/2\pm q$ and incoming $P/2\pm r$, with $0\le P,q,r<2\pi$. The quartic force kernel is proportional to
$$
 \sin q\,\sin r\,\sin(P/2)\,(\cos q-\cos r). \tag{3}
$$
Indeed the two antisymmetrized plane waves on adjacent sites give factors $\sin q$ and $\sin r$, with their center phases cancelling. The current commutator multiplies by the difference of the two current sums, up to a phase. Acting with $D_0$ multiplies by $2i\cos(P/2)(\cos q-\cos r)$ up to sign. These coordinates use the three independent uniform momenta with $P$ understood modulo $2\pi$. At fixed $P$ one momentum from each pair is independent uniform. Changing the branch of $P/2$ shifts both relative angles by $\pi$ and preserves the formulas.

The squared norm is proportional to the integral of the squared kernel with uniform measures. To see the constant is common, use the orthogonal basis of Wick-ordered creation pairs and annihilation pairs with strictly ordered indices within each pair. In any one-particle basis these have tracial squared norm $1/16$, including repeated indices across pairs, by the product trace. Unordering the two pairs gives a common multiplicity. Fix the normalization by $\|F\|^2=1/16$.

Take $A$ obtained by multiplying (3) by a real, even trigonometric polynomial $w(P)$. Translation of one pair of endpoints relative to the other implements a Fourier mode, so $A$ is local at each finite degree. Let brackets denote the probability average with density $2\sin^2(P/2)$ against $dP/(2\pi)$. Then
$$
 \langle F,A\rangle=\tfrac1{16}\langle w\rangle,\qquad
 \|A\|^2=\tfrac1{16}\langle w^2\rangle,\qquad
 \|D_0 A\|^2=\tfrac5{16}\langle\cos^2(P/2)w^2\rangle .
$$
Under relative-angle density $2\sin^2 q$, the second and fourth moments of $\cos q$ are $1/4,1/8$. The ratio of fourth to second moments of the difference of two independent copies is $5/4$.

The key uniform estimate is
$$
 \|D_1 A\|^2\le2\|A\|^2,\qquad \langle D_0 A,D_1 A\rangle=0. \tag{4}
$$
For the second assertion the commutator of two quartic Majorana words is zero unless they overlap in one or three Majoranas, giving degree six or two. The quadratic derivation preserves degree four.

For the first, $\sin q\cos q=\sin(2q)/2$ shows that one pair always has separation one, the other two. Equivalently a current hop changes one endpoint of a nearest-neighbor density interaction by one site. Multiplication by $w$ preserves both pair separations. If the two pairs share a site the only transition moves a single particle by one or three steps. Its longitudinal energy change has modulus at most two for a three-step move, but in this case the shared site lies between the endpoints. More explicitly, for endpoints $i,i+3$ the two possible spectators are $i+1,i+2$. The matrix element, apart from a common fermionic sign, is a linear combination of their centered occupations. The energy change up to sign is
$$
 (n_{i-1}-n_{i+4})+(n_{i+1}-n_{i+2}).
$$
Averaging its square over the two external bits costs at most $1/2+1=3/2$, even weighted by that matrix element squared. A one-step move has change at most one. For four distinct flipped sites $S$, write $\delta_i=\pm1$ for the occupation changes, zero elsewhere. The energy change is
$\sum_{x\notin S}(n_x-1/2)(\delta_{x-1}+\delta_{x+1})$
since occupied-occupied and empty-empty bonds within $S$ have the same centered product after flipping. Matrix element modulus for these fixed flips is independent of the other bits, by the fermion sign rule. Its mean squared energy cost is at most $(8-2+2)/4=2$. The nearest pair removes two incidences and only the same-sign pair at distance two can produce a positive cross term. This argument groups all terms with identical transitions **before** estimating the norm. It also works on the auxiliary rings beyond the fixed support diameter. This proves (4).

Insert $A$ in (2) and approximate $w=(5\cos^2(P/2)+2\Delta^2)^{-1}$ uniformly by even polynomials. The resulting loss is at least $\Delta^2\langle w\rangle/16$. For $a>0$,
$$
 \left\langle(a+5\cos^2(P/2))^{-1}\right\rangle
 =\tfrac25\big(\sqrt{(a+5)/a}-1\big)
$$
by the tangent substitution. This proves the second bound in (1).

## 3. Exact norm at one interacting point

Run `python -IB check.py` with NumPy and SciPy and assertions enabled. In base four use digits $0,1,2,3$ for $I,X,Y,Z$ with the leftmost site least significant. Use words of length at most eleven with even counts of $X,Y$ and odd count of $Z$. The matrix $M$ represents $4G$ at $\Delta=1/2$ on these columns. The coefficient of $4j$ is $+1$ at word 9 and $-1$ at 6. For each column enumerate all intersecting bonds and the three axes. Only a single anticommuting factor contributes. XOR gives the output word and cyclic order gives the sign, with magnitudes $2,2,1$. With one empty digit prepended, at most two leading identity digits need trimming. This includes bonds just outside either end.

The real least-squares search only selects an integer vector $p$ by rounding at scale $s=10^7$. The proof checks
$$
 10^6\|s(4j)-Mp\|^2<79815\cdot16s^2
$$
by an overflow-bounded integer multiplication and unbounded-integer sum of squares. In (2) use $A=p/s$. Both the choice of columns and failure to converge fully in the search can only weaken this variational upper bound. The stored output states a rational threshold so small floating differences in selecting the trial vector need not match bitwise.
