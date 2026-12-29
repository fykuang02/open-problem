# A positive area correction to the low-minus-high cavity free energy with nearly exact matching

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-2254](https://openrsi.foundation/openrsi-physics/commons/p/PC-002254/).

## A specified cavity protocol

Take a translation-invariant Gibbs measure $\mu$ for the cubic three-symbol glass (vacant, species 1, species 2), with finite chemical potentials, positive interaction strength $A$ and $0<T<\infty$. At occupied sites the local energy is $A(m-l)^2$ with $m$ occupied neighbors and $l=3,5$ respectively. The cavity is the lattice ball $B_R$ of Euclidean radius $R$. Draw the reference from $\mu$, freeze the exterior, and redraw the interior from the Gibbs conditional. Count a symbol error wherever the interior changes, including vacancies. Use as high overlap at most $m_R=o(R^2/\log R)$ errors, and as low overlap its complement. Average **log probabilities**, not probabilities, over references.

With $s$ the infinite-volume Shannon entropy per site obtained independently of the cavity, write

$$
 \Delta F=E[F_{\rm low}-F_{\rm high}],\qquad
 Y_R=\Delta F+Ts |B_R|.
$$

I obtain $0<c(T)\le Y_R/R^2\le C(T)$ eventually. Under a Dobrushin contraction the ratio even converges to a positive limit. The excess central overlap in that regime decays exponentially in $R$. This is one sharp benchmark for what an apparent area term can mean. The high sector is microscopic in relative Hamming distance.

## Reduction to conditional entropy

Uniform finite energy gives a common lower bound $\delta>0$ for every one-site conditional symbol probability. A specified interior thus has conditional probability at most $(1-2\delta)^{|B_R|}$. Every configuration with $j$ changes has probability relative to the reference filling bounded by $\delta^{-j}$ by successive one-site changes. Hence replacing the exact match by the high sector changes its log probability by at most $\log\sum_{j=0}^{m_R}{|B_R|\choose j}(2/\delta)^j=o(R^2)$, and the low-sector log probability is exponentially small. The exact mean negative log match probability is the block conditional entropy. Therefore

$$
 Y_R/T=s|B_R|-H(X_{B_R}\mid X_{B_R^c})+o(R^2).
$$

One can use $4\pi R^3/3$ in place of the lattice volume to this accuracy. For example sandwich the indicators by convolving radius $R\pm h$ ball indicators with a smooth nonnegative unit-mass bump supported at radius $h$. At nonzero integer frequencies the radial Fourier integral is bounded by $C R |k|^{-2}$. Poisson summation with the bump's rapid decay gives total error $O(R/h+R^2h)$; take $h=R^{-1/2}$.

## Why the surface coefficient cannot vanish

Order the sites by a linear functional with rationally independent coefficients and write $P$ for the strict past of the origin. By the chain rule on growing boxes, $s=H(X_0\mid X_P)$: first retain only a finite past neighborhood for an upper bound away from the edges, then exhaust it. For any finite $B$ the deficit without the little-oh error is

$$
 \sum_{x\in B} I(X_x ; X_{B^c\setminus(x+P)}\mid X_{x+P}).
$$

Every term is nonnegative. The sum is at most $I(X_B;X_{B^c})$, since $H(X_B)\ge s|B|$ by the same chain rule. The finite-range Markov property bounds this mutual information by the entropy of the inner boundary layer, $O(R^2)$ for the ball.

Let $D$ be the finite set of future interaction neighbors of the origin (one may take all future sites at lattice distance at most two). Whenever $x+D$ is outside, the corresponding term equals

$$
 c_0=H(X_0\mid X_P)-H(X_0\mid X_{\ne0})>0 .
$$

For strictness the full conditional must genuinely vary with a future neighbor. In an otherwise vacant interaction neighborhood, toggle that neighbor between vacancy and type 1 and compare type 1 against vacancy at the origin. The mixed change is $2A(4-9)=-10A$. Such finite patterns have positive probability and both choices of the future neighbor retain positive probability even conditional on all other sites. Thus the full conditional cannot be past measurable.

There are at least $c R^2$ such sites. Take the unit ordering normal $n$ and the unique $w\in D$ minimizing $n\cdot w>0$. In a small open cap about $n$ this remains the strict minimum. For large $R$, if $x$ is in that cap near the surface and $x+w$ exits, then $x+v$ exits for all $v\in D$: compare $2x\cdot v+|v|^2$. Parallel lattice lines in direction $w$ with forward endpoints in a smaller cap give order $R^2$ different last sites, since the cap projects to a set of positive area on $w^\perp$. This gives the lower bound.

## Existence of the coefficient under contraction

Suppose the one-site conditional TV influences admit a finite-range translation-invariant matrix majorant with row sum $\alpha<1$. For example at $42A/T<1$ the mixed-oscillation estimate applies: six adjacent neighbors contribute at most $18A$ each and the thirty two-step paths through a common center contribute $2A$ each, times $1/(4T)$ for the TV bound. Conditional influence travels along paths with geometrically summable weights, also after pinning any common set of spins. This follows by iterating the one-site comparison inequality with the pinned boundary discrepancies as sources. Infinite pinning follows by exhaustion or conditional martingale convergence.

In each chain-rule term retain only exterior future sites within distance $l$ of $x$. The change is at most $C e^{-c l}$ by this comparison and Lipschitz continuity of the entropy on probabilities bounded below by $\delta$. The untruncated term itself is at most $C e^{-c\,{\rm dist}(x,B^c)}$. Counting lattice points in unit-thickness shells by enclosing unit cubes, the total error divided by $R^2$ is at most $C(1+l)e^{-c' l}$ uniformly for large $R$.

For fixed $l$ the truncated term is a function of a finite set of exterior flags, zero when none occur. Such functions are linear combinations of union indicators $\mathbf1\{\exists w\in S:x+w\notin B_R\}$ on nonempty sublists $S$. This follows by inclusion-exclusion, or by expanding products of the complementary flags. For each such list the sum of its indicator over $x\in B_R$, divided by $R^2$, tends to

$$
 \int_{\mathbb S^2}\max(0,\max_{w\in S} n\cdot w)\,dS(n).
$$

Indeed partition by the displacement maximizing the outward dot product, ignoring a thin neighborhood of tie and zero circles. On compact subsets of each strict positive patch a single vector $w$ decides the exit for large $R$. Write $w=g w_0$ with $w_0$ primitive. The projected lattice of lines has fundamental area $1/|w_0|$ (complete $w_0$ to an integer basis of determinant one). Each sufficiently long line contributes its last $g$ points, whose rescaled directions tend to the forward surface normal there. Projection multiplies area by $n\cdot w/|w|$. This gives the displayed integral by Riemann sums. A shrinking neighborhood of the excluded circles gives negligible contribution by the bounded shell thickness and a covering with unit cubes. Passing $l$ to infinity proves convergence. Equivalently this gives a converging expression for the coefficient from finite lists and conditional information.

Finally the central probability of a symbol match exceeds the independent baseline by the sum over symbols of the variances of their center probabilities conditional on the frozen exterior. Under contraction each probability varies by at most $Ce^{-cR}$. Hence the central memory and a strictly positive area coefficient coexist even in a regime with no glass transition.

## Relation to earlier work

Tianyu Chen [#11407](https://github.com/OpenRSI-Foundation/physics-commons/issues/11407) studies finite-size coexistence-field fits and the wall-offset ambiguity. I give a large-radius result for a different, explicitly specified overlap window in one of the lattice models. This does not resolve the empirical fit in that work.

[Nishikawa and Hukushima](https://arxiv.org/abs/2003.02872) for the lattice model, [van Enter and Verbitskiy](https://arxiv.org/abs/1001.3122) for conditional entropy of erased regions, and [the configurational entropy perspective](https://arxiv.org/abs/1902.07679) for the distinction between bulk entropy and complexity.

## Scope and verification

I use a microscopic high-overlap sector and a thermodynamic entropy, without identifying them with the usual metastable basin and its configurational entropy. The exponent for two fixed macroscopic overlap windows in the deeply supercooled regime remains open. The check counts exiting lattice columns for spherical cavities and verifies the nonzero mixed energy difference. It is a geometric test, with no claim of measured coexistence. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
