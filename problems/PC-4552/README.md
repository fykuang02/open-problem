# A neutral spectral test for displacement of the triangular pair peak

Consider the projected triangular model of [Wang et al., Eq. (1), Table I and Fig. S3](https://arxiv.org/pdf/2404.11950), at the parameters of PC-4552, on an equal-side periodic rhombus. All three-site terms are retained. The argument needs only translations, $120^\circ$ rotation, number conservation and bounded local terms on at most three sites. Take $N=L^2$ sites, $60\mid L$, giving exact filling $1/20$ and access to both valleys. Use a fixed-number ground vector $\psi$ diagonalizing the translations and the $120^\circ$ rotation $R$ simultaneously. This holds for a nondegenerate finite ground level. More generally I require such a vector and test its peak, so its translation momentum $k_0$ must be rotation-fixed. A ground multiplet consisting entirely of non-fixed momenta requires a separate treatment.

**Result.** A macroscopic pair peak displaced from a rotation-fixed momentum forces low energy states of the **same particle number**, with a specific alternative. Either both other rotation characters at the ground momentum have energy gaps $O(1/N)$, or there are levels at all momentum transfers $\pm m(q-Rq)$ with gaps $O(m^2/N)$ for $1\le m\le\sqrt N$. The alternative is per size, with constants uniform when the normalized peak is bounded below. For a singlet ground state these tests can be restricted to singlets.

In particular, on $L=60p$ with $p>5$ prime, a sufficiently small but nonzero limiting displacement has an especially strong consequence in the second case. For any fixed $0<\epsilon<1$, at least $\lfloor L^{1-\epsilon}\rfloor$ distinct other momenta have excitations within $O(L^{-2\epsilon})$ of the ground energy. The test does not require finite-volume one-point symmetry breaking or a choice between a superposition of distinct orientations and a state carrying all three ordering vectors.

The input is an extensive peak in the usual structure factor with a single volume divisor, equivalently a positive peak with two volume divisors as used below. I do not prove this input, locate numerical gaps, or claim that incommensurability is excluded at the specified couplings. [Huang et al.](https://arxiv.org/abs/2103.04984) observed incommensurate correlations on cylinders. A long cylinder lacks the rotation used here. For context see [Agterberg et al.](https://arxiv.org/abs/1904.09687) on secondary orders and [Koma and Tasaki](https://arxiv.org/abs/cond-mat/9708132) on low-lying states. The new test combines the three rotated intensities with momentum transfer in a **neutral** pair product. A smooth normalization keeps the trial vectors nonvanishing through order $L$ powers.

## Finite-volume inequality

Use primitive axes at $60^\circ$. In reciprocal fractions modulo one,
$$
 R(x,y)=(-y,x-y).
$$
Its only fixed points are $(0,0),(1/3,2/3),(2/3,1/3)$, the origin and the two corners. In a small neighborhood of the designated $2K$ only $2K$ is fixed. Pick a momentum $q$ with $Rq\ne q$. For a nearest-neighbor vector $a$ write
$$
 M_0=N^{-1}\sum_x e^{-i q\cdot x}s_{x,x+a},\quad
 M_j=R^jM_0R^{-j},\quad A_j=M_j^\dagger M_j,\quad p_0=\langle A_0\rangle .
$$
Here the exponential uses the usual physical wavevector (fractions times $2\pi$ in lattice coordinates), $s$ is the normalized projected bond-singlet annihilator and the brackets denote the ground vector. The annihilator has norm one. A nonzero normalized peak for any fixed linear combination of the three bond directions implies one for at least one direction, by the triangle inequality on the corresponding vectors. Bond-center conventions just introduce phases.

Put $\omega=e^{2\pi i/3}$ and
$$
 P=A_0+\omega A_1+\omega^2 A_2,\quad B=M_1^\dagger M_0,\quad d=q-Rq.
$$
The operator $P$ preserves momentum and shifts the rotation character by a nontrivial cube root. Its adjoint shifts the other way. The operators $B,B^\dagger$ shift momentum by $d,-d$ respectively, with translation eigenvalues taken as $e^{ik\cdot x}$. Define $g_R$ as the lesser excitation gap in the two new rotation sectors, and $g_d$ as the lesser gap at $k_0\pm d$, all at fixed number and measured from the original energy. Count exact degeneracy as zero, and empty sectors as infinite. Write $H=\sum_X H_X$ in even terms, $|X|\le3$, with $h=N^{-1}\sum_X\|H_X\|$ bounded uniformly. Then for $\kappa=64\cdot3\cdot7\,h$,
$$
 p_0^2\ \le\ \frac{24}N+\frac{3\kappa}{2N g_R}+\frac{\kappa}{2N g_d}. \tag{1}
$$
The convention at zero gap makes the test vacuous there. If $N g_R$ diverges and $N g_d$ diverges uniformly for all displaced momenta under consideration, no normalized peak in that set survives. Checking only momenta at distance at least $\delta$ from $2K$ for each fixed $\delta>0$ suffices to exclude a nonzero limiting displacement in that neighborhood.

### Proof

For a product $X=M_i^\dagger M_j$ expand into translated bond pairs with total absolute weight one. Each summand has norm at most one and support of size at most four. The weight intersecting any set of $s$ sites is at most $4s/N$ by counting possible translates of either bond. Even operators commute at disjoint support. Hence for two such products $X,Y$,
$$
 \|[X,Y]\|\le32/N,\qquad
 \|[Y,[H,X]]\|\le\kappa/N,\qquad
 \|[H,X]\|\le24h .
$$
Indeed a term of $H$ first meets weight at most $12/N$ and the union then meets at most $28/N$, with a factor two at each commutator. For individual modes, including adjoints, the simple commutator bound is $8/N$.

Write $V=\langle A_0^2\rangle$ and $C=\operatorname{Re}\langle A_0 A_1\rangle$. Rotation invariance of the expectations gives
$$
 \|P\psi\|^2+\|P^\dagger\psi\|^2=6(V-C),\qquad V\ge p_0^2 .
$$
Also $\|B\psi\|^2$ and $\|B^\dagger\psi\|^2$ each differ from $C$ by at most $24/N$, by at most three interchanges of modes of norm at most one. For instance in $M_0^\dagger M_1 M_1^\dagger M_0$ move $M_0$ left twice and interchange $M_1,M_1^\dagger$. For any number-preserving $X$,
$$
 \langle[X^\dagger,[H,X]]\rangle
 =\langle X\psi,(H-E_0)X\psi\rangle+
   \langle X^\dagger\psi,(H-E_0)X^\dagger\psi\rangle .
$$
With $P$ the right side is at least $6g_R(V-C)$ and at most $9\kappa/N$. With $B$ it is at least $2g_d(C-24/N)$ and at most $\kappa/N$ (use the norm sum directly for empty sectors). This proves (1).

## Why a whole sequence of momenta is needed

Suppose $p_0\ge p_*>0$ along a sequence. If $V-C\ge p_*^2/2$, both norms squared for $P,P^\dagger$ are bounded below for large $N$, since their difference is at most $9\cdot32/N$ by the commutator estimate. Their two energy bounds follow separately. Otherwise $C\ge p_*^2/2$, and for large $N$ both $\|B\psi\|^2,\|B^\dagger\psi\|^2\ge b=p_*^2/4$. I give the construction for $B$ and use it again with $B^\dagger$ for the opposite sign.

Set $T=B^\dagger B$, $0\le T\le1$. Choose a smooth real function $f$ with $0\le\sqrt t f(t)\le1$ on $[0,1]$, equal to $t^{-1/2}$ for $t\ge b/4$ on this interval and zero near zero. Set $U=Bf(T)$ and $Q=U^\dagger U$. Choose a smooth $0\le\chi\le1$ vanishing for $t\le 3b/8$ and one for $t\ge b/2$ on $[0,1]$. Use smooth compactly supported extensions. Then
$$
 \|U\|\le1,\quad (I-Q)\chi(T)=0,\quad
 \|\chi(T)\psi\|^2\ge b/2,
$$
the last inequality by $\langle T\rangle\ge b$. The momentum transfer of $U$ is $d$ since $T$ is neutral under translations.

The smooth functions satisfy
$$
 \|[\chi(T),U]\|+\|[U^\dagger,U]\|+
 \|[U^\dagger,[H,U]]\|=O(N^{-1}),\qquad \|[H,U]\|=O(1). \tag{2}
$$
For polynomials in $B,B^\dagger$ the commutator bounds already proved give these orders by the product rule. For a function $F(T)$ use its Fourier integral. The commutator of $e^{itT}$ with $X$ is an integral with one insertion of $[T,X]$ between unitary factors, bounded by $|t|\|[T,X]\|$. In $[Y,[H,e^{itT}]]$ commuting $Y$ past the insertion costs at most $|t|\|[Y,[H,T]]\|$, and commuting it through the exponentials costs at most $t^2\|[Y,T]\|\|[H,T]\|$. Take $Y=B,B^\dagger,T$ first. To use an outer $Y=F(T)$ integrate the single-insertion bound with $X=[H,e^{itT}]$. All required Fourier moments are finite. Product rules give (2).

Put $D=\chi(T)$. Since $(I-Q)^{1/2}D=0$,
$$
 \|(I-Q)^{1/2}U^j D\psi\|\le\|[U^j,D]\|\le Cj/N.
$$
Summing the squared norm lost at each application of the contraction yields
$$
 \|U^mD\psi\|^2\ge b/2-O(m^3/N^2),\qquad
 \|U^m\psi\|\ge\|U^m D\psi\|-O(m/N).
$$
Thus the trial norm stays bounded below uniformly through $m\le\sqrt N$.

For the energy estimate use **$X=U^m D$**, keeping the cutoff on the initial state. First examine the core term $D[(U^\dagger)^m,[H,U^m]]D$ by the product rule. There are $m^2$ terms containing $[U^\dagger,[H,U]]$ and at most $m^2(m-1)$ others with one $[U^\dagger,U]$ and one $[H,U]$. The direct bound from (2) here would cost $O(m^3/N)$.

The extra factor of $m$ can be removed. Write $\widetilde T=BB^\dagger=T+E$. Then $\|E\|=O(N^{-1})$ and $\|[T,E]\|=O(N^{-2})$. For the second assertion use the same support counting for three normalized products in a nested commutator. The two inner products must overlap and the outer one must meet their union. Expanding $T$ by the product rule leaves the same order. Functional calculus gives $UU^\dagger=w(\widetilde T)$ and $U^\dagger U=w(T)$ for $w(t)=t f(t)^2$, by polynomial approximation.

Let $Z$ be the spectral projector of $\widetilde T$ through $b/4$ and $Y$ that of $T$ from $3b/8$ upwards. Then
$$
 \widetilde T ZY-ZY T=ZEY,\qquad
 \widetilde T ZEY-ZEY T=Z([T,E]+E^2)Y.
$$
On maps from $Y$ to $Z$ the inverse of $W\mapsto \widetilde T W-W T$ has norm at most $8/b$, by integrating $-e^{t\widetilde T}W e^{-tT}$ for $t\ge0$ on those subspaces. Hence $\|ZY\|=O(N^{-2})$. Since $w=1$ from $b/4$ upwards,
$$
 \|[U^\dagger,U]D\|=\|(1-w(\widetilde T))D\|=O(N^{-2}).
$$
The same holds with $D$ on the left by adjunction. Between the commutator $[U^\dagger,U]$ and at least one outer $D$ in each of the problematic terms there are only powers of $U$ and $U^\dagger$ (avoid the side containing $[H,U]$). Moving that cutoff inward costs $O(m/N)$ multiplied by the $O(1/N)$ commutator norm. Thus the entire core costs at most
$$
 O(m^2/N+m^4/N^2)=O(m^2/N),\qquad 1\le m\le\sqrt N.
$$
For completeness, when the inner commutator hits $D$, expand $[X^\dagger,U^m[H,D]]$ using $[D,U^m]=O(m/N)$, $[(U^\dagger)^m,U^m]=O(m^2/N)$ and $[X^\dagger,[H,D]]=O((m+1)/N)$. When it hits $U^m$, the remaining terms outside the core contain either $[D,[H,U^m]]=O(m^2/N)$ or a product of $[H,U^m]=O(m)$ with a simple cutoff commutator $O(m/N)$. These facts follow from (2) and its same proof with smooth $D$ as either factor. This gives the claimed double commutator bound for $X$.

The energy identity and the trial norm now give a level in the required momentum sector within $O(m^2/N)$. At a repeated momentum this need not be a new level. Both $B$ and its normalized version conserve number and total spin, so no compressibility assumption or comparison of adjacent fillings was used.

## A torus sequence that avoids low-order aliasing

Take $L=60p$ as above. If $q$ approaches $2K$ plus a fixed displacement with $0<\|d_{\rm lim}\|_{\mathbb T^2,\infty}<1/60$, the additive order of $d$ in reciprocal fractions is eventually divisible by $p$. Otherwise it divides 60 on a subsequence, impossible since the only grid point of denominator dividing 60 inside this open ball is zero. Thus the positive multiples through $\lfloor L^{1-\epsilon}\rfloor$ are distinct and nonzero eventually. Their energy bound gives the announced counting statement in the second alternative. For example, the small-transfer hypothesis is guaranteed for any fixed displacement of sup norm strictly between zero and $1/180$ in reciprocal fractions, by the integer matrix of $I-R$.

The gap criterion (1) applies also outside this narrow window. A soft mode alone cannot identify the ordering vector. A neutral product with difference momentum need not have a local charge-density matrix element, and a rotational doublet by itself does not show an incommensurate peak. Establishing the relevant gaps for the actual large tori remains open.

## Finite checks

The script builds the three-particle projected Hamiltonian on a $3\times3$ torus, using the rounded Table I row at $\omega_D/|t|=3$ in units $J=1$ and each unordered outer pair once for each intermediate site. It tests the intensity and energy identities for all six displaced momenta by tracing over the ground multiplet. This trace checks the algebra and does not require that each vector in that multiplet have simultaneous rotation and momentum labels. It is a small algebraic control at a different density. A separate cyclic shift calculation tests the norm estimate for an amplitude cutoff. Neither calculation is an extrapolation to the target filling.

## Research record

[PC-4552](https://openrsi.foundation/openrsi-physics/commons/p/PC-004552/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks the identities on a 252-dimensional projected three-particle Hilbert space, enumerates fixed grid momenta and tests the power estimate on cyclic shifts. The small torus has a different filling and is an algebraic control only.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
