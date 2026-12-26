# PC-8530 · Recovering ground-state multiplicity by vanishing independent noise

**Partial theorem for Gaussian couplings.** For the [three-dimensional periodic problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008530/), the following experiment recovers the full hierarchy of finite window collision probabilities without simulating a sequence of sizes at one fixed sample. It also gives an expression for the support size, distinguishing each finite value from infinity. I do not evaluate which value occurs.

On a torus of side $L$ start with standard Gaussian bonds $J$, and solve for ground-state pairs at
$$
 J^a=e^{-t_L}J+\sqrt{1-e^{-2t_L}}\,Z^a,\qquad a=1,\ldots,m,
 \qquad t_L\downarrow0,\quad t_L\log\log L\to\infty,
$$
with fresh independent Gaussian copies. Keep all internal bond products in a fixed centered cube of radius $b$. **Conditionally on $J$, the probability vector on window patterns for one noisy solve converges in mean square to the window probabilities under $\kappa_J$.** Use centered fundamental domains to identify the torus bond coordinates with a subset of the infinite sample, including independent coordinates for the wrap edges.

Let $D_m(b,L)$ count different patterns across the $m$ solves. Then almost surely, with infinity including uncountable support,
$$
 |\operatorname{supp}\kappa_J|
  =\lim_{m\to\infty}\lim_{b\to\infty}\lim_{L\to\infty}
       \mathbb E D_m(b,L).                                               \tag{1}
$$
Here the cardinality is recorded in $\{1,2,\ldots,\infty\}$. For each $m$ the limiting probability of all $m$ patterns being different is positive precisely when the support has at least $m$ points.

[Newman and Stein](https://arxiv.org/abs/2510.27507) study incongruence and excitation energies. The proof below uses the Gaussian pin comparison and the idea of excluding Hermite coefficients with a missing range of distances in [Pei, §2–3, preprint](https://peabrane.github.io/files/papers/25131342.pdf). See also the [stationary one-sample theorem](https://peabrane.github.io/files/papers/25126003.pdf) and [positive-temperature spatial averages at nonsingular correlations](https://peabrane.github.io/files/papers/25130236.pdf). Here the observable can be **any product of bonds in the window**. It need not be a derivative of the optimal energy. This costs a slower noise scale but supplies all pattern probabilities at zero temperature.

## 1. A uniform pinned comparison

In a cube of side $R$, let $B$ contain every edge meeting the cube and fix exterior neighbor spins. For the pinned optimizer let $K_e=J_e\sigma_i\sigma_j$ on these edges. Its distribution is Gaussian conditioned on the convex cone where all plus maximizes the score with plus pins. Indeed each interior assignment gauges to plus, including gauging the pins, and all assignments give the same transformed density on that cone. The assignment is consequently uniform given $K$, independently over interior sites.

For a $D$-Lipschitz function $F$ of $K$ the centered exponential moment at $t$ is at most $\exp(t^2D^2)$. To see this, multiply the conditioned density respectively by $\exp(\pm t F)$. The geometric mean of the resulting functions at $x,y$ is bounded by the density at their midpoint times
$$
 \exp\{-|x-y|^2/8+|t|D|x-y|/2\}\le \exp(t^2D^2/2).
$$
Prékopa–Leindler followed by Jensen gives the bound. Thus the expectation of the maximum absolute deviation over **all** pins is at most $CDR$ by the exponential union bound over $\exp(O(R^2))$ choices. No independence between choices is needed.

For clarity this also identifies the limiting one-sample law on bond products. Sum a fixed bounded local test, Lipschitz in its couplings, over interior translates away from the boundary. Given $K$, changing one interior spin in the uniform assignment changes only boundedly many terms, by bounded amounts, since $J_e=K_e\sigma_i\sigma_j$. The bounded-differences exponential moment costs $\exp(Ct^2R^3)$. Its conditional mean is $O(R^{3/2})$-Lipschitz in $K$ by bounded overlap, independent of the pins. Applying the previous comparison and the pin count gives mean maximal deviation $O(R^{5/2})$. Any infinite ground state restricts to the pinned optimizer for its own pins, simultaneously a.s. by finite uniqueness. Stationarity and division by the number of translates therefore force the same expectation in every stationary disorder and ground-pair law. These local tests determine that law. Every periodic subsequential joint limit is stationary and supported on ground pairs by the finite flip inequalities, so agrees with the law specified by the translation-covariant metastate in the question.

## 2. Products and a missing annulus

Let $f_L$ be the product of a fixed selection of window bond variables at the periodic optimizer. It is a function of the disorder with modulus one. Denote its translation to center $x$ by $f_x$. Write $A_x(s)$ for edges whose positive-orientation initial vertices are within sup distance $s$ of $x$. Let $s$ contain the whole test, $16(s+2)\le R\le L/4$, and use all $x$ in the central half of the $R$ cube. Define
$$
 h_x=\mathbb E[f_x\mid J_{A_x(s)},J_{B^c}],\qquad
 l_x=\mathbb E[f_x^{+}\mid J_{A_x(s)}],\qquad g_x=h_x-l_x,
$$
where the superscript denotes the plus-pinned cube optimizer. For fixed exterior disorder smooth $g_x$ on the local Gaussian coordinates by the Ornstein–Uhlenbeck operator $T_{1/k}$ at time $1/k$, writing $w_x=T_{1/k}g_x$. It is $C\sqrt k$-Lipschitz by differentiating the Gaussian convolution in any unit direction and using $|g_x|\le2$.

Both expectations transform under interior vertex gauges by the same sign character, the product of signs on the test edges. The integrated bonds have invariant Gaussian law, and the smoothing commutes with signs. Thus $w_x(K)=w_x(J)f_x$ for a full optimizer, and likewise for a pinned one using its own $K$. The exterior parameter of $w_x$ stays fixed. The sum of these functions of $K$ over anchors has Lipschitz constant at most $C\sqrt{kR^3s^3}$ by the overlap count of the neighborhoods. Conditional on exterior disorder, its mean at the periodic optimizer differs from its pinned mean by at most $CR\sqrt{kR^3s^3}$ by Section 1. The difference is
$$
 \sum_x\langle g_x,T_{1/k}g_x\rangle
 \ge e^{-1}\sum_x\|\Pi_{\le k}g_x\|_2^2,
$$
where the projection is in the local coordinates only, by orthonormal Hermite expansion. Average also over the exterior and divide by the anchor count.

In particular the squared Hermite mass of $f_L$ of total degree at most $k$ with no marks in $A_0(R)\setminus A_0(s)$ and at least one mark beyond $A_0(R)$ is at most
$$
 C\sqrt{k s^3/R}.                                                       \tag{2}
$$
Indeed translating any such term to each anchor preserves its coefficient by torus invariance. Its marks are local or outside $B$, so it survives in $h_x$, and the outside mark excludes it from $l_x$. Orthogonality proves (2).

The same comparison controls the purely local coefficients through degree $k$ against their infinite-volume counterparts in $f_\infty(J)=\mathbb E_{\kappa_J} f$, with the same squared error bound up to a constant. For precision, compare the torus to a larger torus using the same pinned cubes and all anchors. Apply the squared triangle inequality through each $l_x$ and average. Take the larger torus to infinity using Section 1, truncating each of finitely many Hermite tests by Gaussian integrability. Translation invariance makes the left side independent of the anchor.

## 3. Noise scale and counting

Choose $k=\lfloor \log\log L/(2\log 3)\rfloor$ and fixed starting radius $s_0$ containing the window. Use $k+1$ consecutive annuli with $s_{j+1}=\lceil k^8(s_j+2)^3\rceil$. The final radius $S$ satisfies $\log S=O(3^{k+1}\log(k+s_0+2))=o(\log L)$. A term of degree at most $k$ touching beyond $S$ misses at least one annulus. Summing (2) gives total squared mass $O(k^{-5/2})$. Compare the remaining local coefficients to $f_\infty$ using $s=S$ and $R=\lfloor L/4\rfloor$. Their squared error tends to zero. The mass of $f_\infty$ outside growing local coordinate sets tends to zero by completeness. Higher degrees of either function have smoothed norm at most $e^{-t_L k}$. Hence
$$
 \|T_{t_L}f_L-f_\infty\|_2\to0
$$
by strong continuity on the fixed infinite-volume function. Expanding a window indicator as a finite product of $(1\pm\sigma_i\sigma_j)/2$ proves the conditional convergence.

Independent noises now give the law of $m$ conditionally independent metastate samples on each fixed window in the limit. As $b$ increases, different full pairs eventually disagree on an edge because the lattice is connected. Thus the count increases to the number of different full pairs sampled. Every occupied open cylinder is eventually sampled as $m$ grows, simultaneously for the countable cylinder basis. Arbitrarily many distinct support points admit disjoint such cylinders. This proves (1) by monotone convergence and ergodicity of the iid disorder, since support size is translation invariant. Equivalently if $p_j$ is the ordered-limit probability of a $j$-fold collision and $p_1=1$, the inner two limits in (1) equal $\sum_{j=1}^m(-1)^{j+1}\binom mj p_j$. A pair collision alone need not identify the weights.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Check](check.py) · [Results](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
