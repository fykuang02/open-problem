# PC-6532 · Strong-field spin memory with a single quasiperiodic phase

**Lean supplement.** See the [proved components and remaining hypotheses](../../research-notes/chains-20261231/lean/README.md) and [comparison with the full question](../../research-notes/chains-20261231/lean/SCOPE.md). The full task remains open here.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Partial result for the [golden-frequency Heisenberg chain](https://openrsi.foundation/openrsi-physics/commons/p/PC-006532/). We obtain the coefficient of the lost memory throughout a superpolynomial time window and the weight of a shrinking spectral interval. The weight of the atom at zero is only bounded from above. The distinction matters for this question.

## Statement

Use $J$ as energy unit, $w=W/J$, $\beta=(\sqrt5-1)/2$, $s=\sin(\pi\beta)$, $Z_i=2S_i^z$, and
$$
H=\sum_i\mathbf S_i\cdot\mathbf S_{i+1}
+\frac w2\sum_i\cos(2\pi\beta i+\phi) S_i^z .
$$
Let $C_w(t)$ be the uniform phase average of the normalized tracial autocorrelation of $Z_0$, in the infinite-volume limit of the zero-magnetization sector with site zero in the bulk. The site label can be shifted into the phase. At any fixed $w,t$ this agrees with the full infinite-temperature product trace. Indeed the reduced state of the sector on any fixed interval converges to that trace by hypergeometric sampling. Finite-range Lieb–Robinson approximation then gives the claim, including for products at two times. This order of limits will be used throughout.

For fixed $0<a<1/4$ put $T_*=\exp[(\log w)^{1+a}]$. Uniformly for $0<T\le T_*$ as $w\to\infty$,
$$
\boxed{\displaystyle
 \frac1T\int_0^T C_w(t)\,dt
 =1-\frac{1}{\pi w s}\int_{\mathbb R}
 \frac{1-\operatorname{sinc}(T\sqrt{1+x^2})}{1+x^2}\,dx
 +O_a(w^{-1-1/1000}).}
\tag{1}
$$
Here $\operatorname{sinc}(u)=\sin(u)/u$. In particular the asymptotic loss is $1/(ws)+o(1/w)$ whenever $T\to\infty$ in the indicated window.

For the probability spectral measure defined by $C_w(t)=\int e^{it\omega}d\mu_w(\omega)$,
$$
 \mu_w([-\eta,\eta])=1-\frac1{ws}+O_a(w^{-1-1/1000}),
 \qquad w/T_*\le\eta\le w^{-2}.
\tag{2}
$$
It follows that $\lim_{T\to\infty}T^{-1}\int_0^T C_w(t)\,dt=\mu_w(\{0\})\le1-1/(ws)+O_a(w^{-1-1/1000})$. We do not conclude that this limit is positive at any fixed $w$.

## 1. Separation of distinct resonance phases

Set $m=\lceil 8(\log w)^a\rceil$ and take an open block $B=[-40(m+1),40(m+1)]$ of length $n$. Constants of size $\exp[O(n^4\log^3(2n))]$ are $w^{o(1)}$. Write $z=\exp(2\pi i\beta)$. We use
$$
 |P(z)|\ge \exp[-O(n^4\log^3(2n))]
\tag{3}
$$
for every nonzero integer polynomial of degree $O(n)$ with coefficients polynomially bounded in $n$ (fixed absolute exponents). The same holds for Laurent polynomials of comparable span.

For clarity, this follows from the [main theorem of Mignotte and Waldschmidt, Math. Ann. 231 (1978), pp. 241–242](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/PPN235181684_0231__0_0.pdf#page=3). For any root $u$ close to $z$ of exact algebraic degree $d$, use their $\alpha_1=-1$, $\log\alpha_1=i\pi$, coefficient $2\beta$, and $\alpha_2=u$ with logarithm near $2\pi i\beta$. The linear form is nonzero by Gelfond–Schneider. In their notation $D\le2d$, $S_0,S_1=O(1)$ and $S_2=O(d+\log n)$, since the minimal polynomial has height at most $2^d$ times the Mahler measure of $P$, itself bounded by its coefficient sum. We may enlarge the height bounds to cover the chosen logarithms and take $E=e$. Thus $|z-u|\ge\exp[-O(d^4\log^3(2n))]$. The nearest root's multiplicity is at most $O(n/d)$. To bound all other distinct roots from $z$, their mutual separation is at least $\exp[-O(n^2\log n)]$. Indeed apply the nonzero integer discriminant to the primitive square-free part, whose leading coefficient is at most that of $P$ in modulus, and bound all other differences by twice the Cauchy root bound $n^{O(1)}$. Except for the nearest distinct root all distances from $z$ are at least half this separation. Multiplying yields (3), including repeated factors.

For two different spin strings, the field energy difference divided by $w$ is
$\frac12\operatorname{Re}(e^{i\phi}\sum_{j\in B}v_j z^j)$ with $v_j=0,\pm1$. By (3) its amplitude is at least $w^{-o(1)}$. There are at most $2\cdot3^n$ zeros over all vectors. Distinct zeros on the circle are separated by $w^{-o(1)}$, since the determinant of the two sine/cosine coefficient vectors is given up to constants by the imaginary part of a product of one polynomial and the conjugate of the other. Twice $i$ times that imaginary part is an integer Laurent polynomial evaluated at $z$. Parallel vectors can have exactly the same zeros and must be grouped.

Use disjoint arcs about the distinct zeros of equal radius $\rho\le 1/10$, one quarter of the smallest separation capped at $1/10$. Outside the arcs all field differences have modulus at least $w^{1-o(1)}$. Inside an arc centered at $\phi_0$, write $\theta=\phi-\phi_0$ and the field as
$$
 wD(\phi)=w\cos\theta\, D_0+y E,\qquad
 D_0=D(\phi_0),\quad E=D'(\phi_0),\quad y=w\sin\theta .
$$
All transitions changing $D_0$ still have differences at least $w^{1-o(1)}$. Between distinct strings of the same $D_0$ energy all slopes (differences of $E$) have modulus at least $w^{-o(1)}$. At most one nearest-neighbor hopping bond preserves $D_0$, since its zero phases satisfy $\phi_0+(2j+1)\pi\beta=0\bmod\pi$ and $\beta$ is irrational. This does not exclude simultaneous higher-order resonances.

## 2. The second splitting

Retain the Ising diagonal interaction and any one preserving hopping bond, forming $L=y E+\sum Z_j Z_{j+1}/4+\text{retained hop}$ inside $B$. It commutes with $D_0$. If there is a retained hop on $j,j+1$, diagonalize $L$ by a rotation $U$ on the bond controlled by its nearest outside spins (omit absent neighbors). It mixes only opposite-spin states. The bare detuning including spectators is
$$
 x=\pm s y+(Z_{j-1}-Z_{j+2})/2,\qquad \Omega=\sqrt{1+x^2}
$$
with absent neighbors set to zero. The hopping is $1/2$. The resulting diagonal $L_d=ULU^\dagger$ has interaction span at most four. Without a retained bond take $U=I$.

Apart from a set of total phase probability $O(w^{-1-1/100+o(1)})$, all gaps of $L_d$ within each $D_0$ eigenspace are at least $w^{-1/20}$. Here is the argument. For $|y|$ above $Y=w^{o(1)}$ large enough, the bare diagonal slopes separate all levels by more than $4n$ and the interaction has norm at most $n$. For $|y|\le Y$, two eigenvalues from the same mixed pair differ by at least one. Otherwise their difference is affine in $y$ plus at most two terms of the form $\pm\Omega/2$. Form the product over all independent sign choices. This is a polynomial of degree $p\in\{1,2,4\}$ with leading coefficient of modulus at least $w^{-o(1)}$. Indeed each choice at $y\to+\infty$ compares distinct bare strings in the same $D_0$ sector. Even equal radicals can be flipped independently for this argument. Exclude the $w^{-1/100}$ neighborhoods of real parts of the roots in $y$. The product is at least $w^{-4/100-o(1)}$ and all other factors are bounded by $O(n(1+Y))$. Taking a union over at most $2\cdot 3^n$ centers and $4^n$ pairs proves the bound, since $d\phi/dy=O(1/w)$. No independence of denominators was assumed.

## 3. Local rotations with a remote boundary

We give details to ensure the splitting calculation applies to the full dynamics. Work first on $B$ alone. In the first rotation introduce a scalar $u$ multiplying the internal interaction, with field $H_0=wD(\phi)$ unchanged. At order $j=1,\dots,m$ take the order-$j$ part changing $D_0$ and divide its matrix entries by the corresponding differences of $H_0$ to form the anti-Hermitian $S_j$ with $[H_0,S_j]=F_j$. Conjugate by $\exp(u^j S_j)$. Outside all arcs divide every off-diagonal entry instead. The map acts separately on each interval term without enlarging support because field differences are additive. A degree-$j$ term has span at most $j+1$ by overlap in commutators. The leading retained interaction is precisely that in section 2.

Here and below measure series by sums of interval operator norms, weighted by $R^j$ on degree $j$. Use representations as lists of interval terms, discard zero brackets, and split into retained and removed pieces by block pinching or diagonal pinching. Pinching is contractive and the removed norm is at most twice the input. For first-stage division the norm multiplier is at most $b=2^{O(n)}w^{-1+o(1)}=w^{-1+o(1)}$ by entrywise bounds. If the weighted perturbation norm is $A$, then one conjugation gives
$$
 A'\le A+C b A^2\quad(b A\ll1).
$$
The leading cancellation replaces a coefficient by its pinching. Higher brackets with the reference start with $-F_j$ and one further bracket, and all new brackets with the perturbation cost one generator factor. This also proves absolute summability. With $R_1=w^{9/10}$ the initial norm is $O(n R_1)$, and $m b n R_1=o(1)$, so the same order bounds all steps. At $u=1$ the discarded tail costs $O(n R_1^{-m})$. The generators' unweighted norms sum to $w^{-1+o(1)}$ by summing $O(b n R_1^{1-j})$. The coefficients of degree $k+1$, $1\le k<m$, have norm $O(n R_1^{-k})$.

In an arc conjugate by $U$ and relabel those latter coefficients as degree $k$ in another parameter $v$. They have span at most $k+5$ and commute termwise with $D_0$. The new reference is $w\cos\theta\,D_0+L_d$. Eliminate every off-diagonal part at degrees $1,\ldots,m$ with the same construction. The divisor is the $L_d$ difference, because each transition preserves $D_0$. It depends on at most three extra sites on either side, and division can be done conditional on these spectator bits. The norm multiplier is at most $b_2=2^{O(n)}w^{1/20}$. Coefficients remain termwise $D_0$-preserving. At degree $k$, spans before division are at most $13k-7$ and those of generators at most $13k-1$, by the overlap rule, including brackets with the reference since their first bracket is exactly the removed term. With $R_2=w^{1/2}$ the initial norm is $O(n R_2/R_1)$, and $m b_2 n R_2/R_1=o(1)$. Thus at $v=1$ all second generators together cost at most $w^{-0.85+o(1)}$ and all final diagonal corrections together at most $O(n/R_1)$. The discarded tail is $O(n R_2^{-m}/R_1)$. Outside arcs the first rotation already suffices.

Extend the rotations by identity to the whole chain. Terms entirely outside $B$ commute with them. On either boundary bond the first rotation has weighted expansion bounded by $O(1)$ at $R_1$ since the weighted generator sum is $O(mbnR_1)$, and the analogous bound holds at $R_2$ for the second. Retain terms up to degree $m$ in each expansion, with the single rotation $U$ in between. The total boundary discarded norm is $O(R_1^{-m}+R_2^{-m})$. The retained terms reach at most $m+3+13m+2$ sites into $B$, far from zero. The diagonal internal Hamiltonian contains only terms of span at most $13m+4$. Under this diagonal Hamiltonian $UZ_0U^\dagger$ evolves using only the terms meeting its support. These terms extend at most $13m+8$ sites from zero, disjoint from the retained boundary because $13m+8+m+3+13m+2<40(m+1)$. The retained exterior and boundary therefore commute with the entire diagonal evolution of the rotated observable.

By Duhamel the discarded terms change the autocorrelation by $O(T_* n R_2^{-m})=O(w^{-2})$. Except for $U$, replacing the rotated observable by the bare one inside the rotation costs $O(w^{-0.8})$ in norm. The estimates are independent of the volume beyond $B$.

## 4. Trace and phase integral

Use the identity $1-C(t)=\tfrac12\|Z_0(t)-Z_0\|_2^2$ at fixed phase in normalized trace. If no retained hopping bond touches zero, the bare diagonal observable is conserved by the retained system, giving loss $O(w^{-1.6})$. Otherwise the norm of the change of $UZ_0U^\dagger$ under diagonal evolution is $O((1+|y|)^{-1})$, from its off-diagonal matrix element $1/\Omega$. Thus the error from the changed observable in the squared norm is
$$
 O(w^{-1.6}+w^{-0.8}/(1+|y|)).
$$
After phase integration this is $O(w^{-1.6}+w^{-1.8}\log w)$. For the rotated observable, each pair has frequency $\Omega+O(n/R_1)$ with the same matrix element. The time average replaces the cosine by sinc. Since $|u\operatorname{sinc}'u|\le2$, using the uncorrected frequency costs $O((n/R_1)/(1+y^2))$ uniformly in $T$, integrable with phase weight $O(1/w)$. The excluded set from section 2 contributes at most twice its probability.

For each spectator assignment the bare averaged deficit is
$$
 \frac{1-\operatorname{sinc}(T\Omega)}{2\Omega^2},
$$
since half the inputs are antiparallel and a flip changes the correlation by two. Each of two incident bonds has two zero phases. Each such arc contributes with density $dy/(2\pi w\sqrt{1-y^2/w^2})$. Extending to the whole real line with flat density costs $O(w^{-2+o(1)})$ by the integrable quadratic tail, the radius lower bound and the Jacobian correction $O(y^2/w^2)$. Changing variable to $x$ removes the spectator shifts and gives the factor $1/s$. This proves (1).

For (2), stationarity gives a symmetric probability spectral measure. The triangular average $2T^{-2}\int_0^T (T-t)C_w(t)\,dt$ equals $\int\operatorname{sinc}^2(T\omega/2)\,d\mu_w$. Integrating (1) gives $1-1/(ws)+O(w^{-1-1/1000}+1/(wT^2))$. At $T=w$ the filter is at least $1-O(w^{-2})$ in the interval of (2), while at $T=T_*$ it is at most $4/w^2$ outside. This proves both bounds. The infinite-time identity follows by dominated convergence.

## Scope and sources

The [original numerical work](https://arxiv.org/abs/1212.4159), [finite-size scaling](https://arxiv.org/abs/2109.08408), [crossover study](https://arxiv.org/abs/2408.02590), [long-range resonances](https://arxiv.org/abs/2510.24704) and [review](https://arxiv.org/abs/2604.12464) motivate separating long preasymptotic memory from a fixed-coupling phase. Our method builds on [slow thermalization by local elimination](https://arxiv.org/abs/2308.08462) and our [random-field PC-4544 result](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5439/). The second splitting addresses the single common phase, for which the independent-field estimate fails. Constants from (3) can be extremely poor. The proof gives no experimentally practical crossover scale.

Run `python -B check.py` with NumPy and SciPy for checks of the spin normalization and the phase integral. Neither these checks nor (1) establish an eigenstate area law or the Lean milestone.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
