# Constructing a Gibbs purification at inverse-square decay with on-site quantum hopping

Partial extension of [PC-5539](https://openrsi.foundation/openrsi-physics/commons/p/PC-005539/). Feng-Yuan Kuang (Huazhong University of Science and Technology), with AI assistance.

## 1. Result

For an ordered finite spin system let
$$
 B=\max_{1\le i<n}\sum_{Z:\,\min Z\le i<\max Z}\|h_Z\|
$$
be the maximum cut weight. The site dimension $d$ and body order $k$ are fixed. Sites are paired with their copies. Set $b=\beta/2$ and $\Omega=\operatorname{vec}(e^{-bH})/\|e^{-bH}\|_F$ in the specified product basis. I show the following.

1. For arbitrary Hermitian terms and any temperature, the sum of Schmidt coefficients of $\Omega$ at each spatial cut is bounded by $\exp[b(1+d^{2k})B]$. Thus at $\beta B=O(\log(2n))$ there is a polynomial-bond approximation to Euclidean tolerance $\epsilon$.
2. Suppose the Hamiltonian is
$$
 H=D-\sum_{i=1}^n A_i,\qquad D=\sum_Z D_Z ,
 \tag{1}
$$
where each $D_Z$ is diagonal real of arbitrary sign in that basis, each $A_i$ is real symmetric entrywise nonnegative on a **single** site, and $B$ is computed for this presentation. There is a randomized classical algorithm with success probability at least $1-\delta$ producing a normalized MPS of distance at most $\epsilon$ from $\Omega$ in polynomial time in $n,1/\epsilon,\log(1/\delta)$ and the input length, provided
$$
 \beta B\le C\log(2n),\qquad
 \beta\left(\sum_Z\|D_Z\|+\sum_i\|A_i\|\right)\le {\rm poly}(n)
 \tag{2}
$$
for fixed bounds. We take rational inputs including $\beta>0$ and allow one overall inverse square root of a positive rational for normalization. Diagonal parts of on-site terms can be placed in $D$. The construction allows zero hopping entries, disconnected on-site hopping graphs and very small nonzero rational entries.

At fixed $\beta$, the inverse-square version of the problem's pair hypothesis gives $B\le J_0\sum_{r<n}1/r$ since at most $r$ pairs at distance $r$ cross a cut. Its per-site hypothesis gives the total norm bound. This covers, for instance, transverse-field Ising chains with arbitrary signs of the Ising interactions and inverse-square tails. The diagonal and quantum parts need not commute. On a chain of logarithmic-size cut weight the construction also applies without a spatial decay hypothesis. On bounded-cut chains it allows temperatures down to inverse logarithmic order under (2).

**Comparison.** [Titov, #324](https://github.com/OpenRSI-Foundation/physics-commons/issues/324) solves the original fixed-temperature construction for general interactions of bounded cut weight, including powers above two. The [proof, Sections 1–2 and 8](https://github.com/DTitovAI/physics-commons-research/blob/ab7e6ba292f23278a37730c1fa12d01e739cc6e9/pc-5539/proof.md) controls Schmidt $p$ norms using a real-time filter and does not conclude at the inverse square. Here a direct imaginary-time expansion gives a nuclear norm estimate, and the constructive part uses sampling and amplitude estimation instead of integrating a real-time filter. See also [Kim et al.](https://arxiv.org/abs/2509.12014) for the existence problem and [Achutha et al.](https://arxiv.org/abs/2409.02819) for earlier thermal algorithms. I build on the canonical-path strategy of [Crosson and Harrow](https://arxiv.org/abs/1812.02144) for path-integral Monte Carlo. Thermal sampling alone does not output a purification. The conversion below uses the open-endpoint path problem as well as the periodic one, and makes the MPS from nested restricted Gram matrices. Compare [sample and query access](https://arxiv.org/pdf/1811.00414#page=7).

The construction at logarithmic cut weight is restricted to (1). There is no claim of a deterministic algorithm there, or a general algorithm for nonstoquastic or intersite quantum hopping at inverse-square decay.

## 2. A cut estimate by imaginary time

Fix a cut and write $H=H_L+H_R+V=H_0+V$. At this cut decompose $V=\sum_j c_j U_j\otimes V_j$ into tensor products of contractions with $\sum_j |c_j|\le d^{2k}B$, using matrix units. In the ordered expansion of $e^{-bH}$ at $H_0$, each order-$m$ integrand after this substitution is a sum of products of one left and one right operator. On the left each word has the form
$$
 e^{-s_0H_L} U_{j_1} e^{-s_1H_L}\cdots U_{j_m}e^{-s_m H_L},
 \qquad s_i\ge0,\quad \sum_i s_i=b.
$$
Its Frobenius norm is at most $\|e^{-bH_L}\|_F$ by Schatten Hölder with exponents $2b/s_i$ on exponentials and infinity on insertions. The identical bound holds on the right. The coefficient matrix of the vectorization of a product across the cut has nuclear norm equal to the product of the two Frobenius norms. By the triangle inequality and the simplex volume $b^m/m!$, the unnormalized cut norm is at most
$$
 e^{b d^{2k}B}\|e^{-bH_0}\|_F .
$$
The ratio of this last Frobenius norm to $\|e^{-bH}\|_F$ is at most $e^{bB}$ by eigenvalue perturbation. This proves assertion 1 with $S=\exp[b(1+d^{2k})B]$ as a bound on the Schmidt sum. The Euclidean residual after the first $R$ Schmidt values is at most $S/\sqrt R$ since every subsequent coefficient is at most $S/R$. For a simultaneous MPS bound use successive best projections as in Section 5 with no sampling error.

## 3. Two path problems with polynomial mixing

We construct nonnegative amplitudes $f(x,y)$ for an operator close to $e^{-bH}$ after normalization, with efficient approximate access both to $f/\|f\|_F$ and to samples of its square. Here $x,y$ are endpoint configurations, with the paired-site string obtained by interleaving them.

### Product formula

Let $0<\epsilon\le1$, $\xi=\epsilon/(100n)$, $A=\sum_i A_i$ and $M\ge1+b(\sum_Z\|D_Z\|+\sum_i\|A_i\|)$ a rational upper bound of polynomial magnitude, e.g. using entrywise sums for the local norms. For $m=\lceil100 M^2/\xi\rceil$ use
$$
 T=e^{-bD/(2m)} e^{b A/m} e^{-bD/(2m)},\qquad f(x,y)=(T^m)_{xy}.
$$
The real symmetric $T$ is positive definite and entrywise nonnegative. Put $X=-bH$. Writing $v=M/m\le 1/10$, expansion by total degree gives $\|T-I-X/m\|\le e^v-1-v\le v^2$ and $\|T-I\|\le 2v$. The log series therefore gives $\|m\log T-X\|\le 6M^2/m$. For Hermitian $X$ the map $X\mapsto e^X/\|e^X\|_F$ is $2$-Lipschitz from operator to Frobenius norm. Indeed the exponential derivative in direction $Y$ integrates $e^{(1-s)X}Y e^{sX}$, whose Frobenius norm is bounded by $\|Y\|\|e^X\|_F$ by Hölder, and differentiating the normalization costs at most another such relative term. Thus the normalized vector $\psi$ of $f$ is within $\xi$ of $\Omega$. This avoids a Trotter step count exponential in the volume.

### Path measures

For the open problem fix endpoints $x,y$ and sum the $m$-step paths between them. For the closed problem use a periodic path of $2m$ steps, with distinguished time zero. The normalizing sums are $f(x,y)$ and $\operatorname{tr}(T^{2m})=\|f\|_F^2$, respectively. Under the closed law, the configurations at zero and $m$ are distributed as $\psi(x,y)^2$ by symmetry of $T$.

A variable $w_i$ consists of the entire path of one site. The weights factor into products of on-site transition entries of $e^{b A_i/m}$ times $\exp(-U)$, with $U$ the sum of the diagonal potentials across imaginary time, using coefficient $b/m$ per slice and half weight at the two open endpoints. For the periodic path each slice is counted once. A given $D_Z$ contributes at most $\beta\|D_Z\|$ in absolute value in either problem. An entry of an on-site transition matrix is positive precisely within a connected component of the corresponding hopping graph, by the nonnegative exponential series. Thus vanishing $f(x,y)$ can be detected exactly, and otherwise the support of each path problem is a Cartesian product of on-site path sets.

Use the same paths with weight $\exp(-aU)$ for $0\le a\le1$, retaining all transitions. Consider the lazy heat bath with probability $1/2$ of doing nothing, otherwise replacing one uniform site's whole path by its conditional law. With other sites fixed, all the diagonal terms involving this site give one-body slice weights. Conditional replacement is done by the elementary transfer recurrence over the $d$ possible local states, with fixed endpoints in the open case and enumeration of the initial state in the periodic case.

### A uniform congestion bound

Write $\pi$ for the target path probability at this $a$, and $P$ for the lazy kernel. Route $(s,t)$ by replacing complete site paths in order from left to right, skipping self-loops. At the directed change $z\to z'$ on site $i$ the pre-change state is $z=(t_{<i},s_{\ge i})$. Encode the pair by $w=(s_{<i},t_{\ge i})$ given the edge. The encoding is injective, and $w_i=z'_i$. The on-site factors cancel in
$$
 \pi(s)\pi(t)\le e^{4\beta B}\pi(z)\pi(w)
$$
because only terms crossing the cut immediately before $i$ need an estimate. Further, the marginal probability of the value $w_i=z'_i$ under $\pi$ is at most $e^{8\beta B}$ times the conditional probability of $z'_i$ given $z_{-i}$. Indeed the non-singleton terms containing $i$ cross at least one of its two neighboring cuts. They contribute at most $2\beta B$ in absolute value, so any two environments change each unnormalized conditional weight and the normalizing sum by ratios at most $e^{4\beta B}$ each. This argument also covers endpoints of the chain.

Summing over all encoded pairs using the directed edge, with their path lengths at most $n$, now costs at most
$$
 2n^2 e^{12\beta B}\,\pi(z)P(z,z').
 \tag{3}
$$
Applying Cauchy-Schwarz on the routes to the variance formula $\tfrac12\sum_{s,t}\pi(s)\pi(t)|g(s)-g(t)|^2$ gives the Poincaré inequality with the same prefactor $2n^2 e^{12\beta B}$ times the Dirichlet form. The chain is irreducible on its product support. Its laziness and the spectral theorem give total variation error at most $\exp[-j/(2n^2e^{12\beta B})]/(2\sqrt{\pi_{\min}})$ after $j$ steps from any supported path. A singleton support needs no sampling.

The logarithm of $1/\pi_{\min}$ is polynomial in input size and $m$. In fact if the smallest positive entry of any $b A_i/m$ is at least $2^{-p}$, each positive transition is at least $2^{-pd}/d!$ by a simple path of length at most $d-1$ (identity on the diagonal). In the absence of positive entries take $p=0$. The entire path space has at most $d^{n(2m+1)}$ elements, the product of transition entries on a path is at most $e^{2M}$ and $|U|\le2M$. Rational input gives a polynomial $p$. A supported initial path can be chosen by keeping each site constant until its final required transition. Thus (3) gives polynomial mixing by (2), including for rare prescribed endpoints.

## 4. Relative queries and arithmetic

For either supported path problem denote its normalizing sum by $Z(a)$. At $a=0$ it factors into on-site entries of $e^{b A_i}$ in the open case and on-site traces of $e^{2b A_i}$ in the closed case. Let $J=\lceil 2M\rceil$. Estimate each consecutive ratio by
$$
 \frac{Z((j+1)/J)}{Z(j/J)}
 =\mathbb E_{j/J}\, e^{-U/J}.
$$
These observables lie in $[e^{-1},e]$. To obtain relative precision $0<\alpha<1/2$ with failure probability $\lambda$, it is enough to have relative precision $\alpha/(10J)$ in each ratio and $\alpha/10$ initially. Independent runs from a fixed supported start, with variation error and observable rounding error both below $\alpha/(1000J)$, give the ratio estimates using $O((J/\alpha)^2\log(2J/\lambda))$ samples per stage by Hoeffding's inequality. Multiplication gives the requested precision. Applying this at a constant factor finer tolerance for the two sums, including square-root rounding, gives relative queries to $\psi(x,y)$, with zeros flagged exactly. No estimator of an exponentially small endpoint event by its frequency is used.

All these operations admit ordinary bit complexity. For precision $\rho$ in total variation of a path sample, mix to error $\rho/2$ and allow $\rho/(2j)$ error per update over $j$ steps. Products of $O(m)$ nonnegative approximate transition and slice weights of relative error $\nu$ change positive weights by factors $\exp(O(m\nu))$, preserving zeros. Choose $\nu$ sufficiently small of order $\rho/(m j)$ and round random choices with total error within the remaining constant-factor budget. The transfer recurrence can be done exactly with rational rounded weights, using a common dyadic denominator per slice and polynomial bit lengths for the path count and products. Drawing a path by sequential conditioning requires only polynomially many choices, each approximable by dyadic probabilities. Positive transition lower bounds from Section 3 and the bound on $M$ ensure relative weights and initial normalizers are computable by exponential Taylor series to polynomially many bits. For example the scalar majorant remainder at order $l$ for argument norm $z$ is $e^z z^{l+1}/(l+1)!$, so order $O(z+p')$ suffices for $p'$ bits of absolute accuracy. The same method applies to the fixed-dimensional matrices. Small nonzero rationals cause only polynomial bit overhead.

## 5. Converting the access to a normalized MPS

The rest uses only the estimates on $\psi$, square sampling, and the nearby Schmidt-sum bound. We give the details to specify the precision that is needed for the construction. First aim for a constant success probability above $3/4$.

Take an integer upper bound on $S$ polynomial by (2), still denoted $S$, and put
$$
 R=\lceil (S/\xi)^2\rceil,\qquad L=d^2 R,\qquad
 \tau=\xi^2/(20 L^2).
$$
There are $n-1$ prefix steps. Begin with the one-dimensional empty prefix, and at step $i$ enlarge the preceding retained orthonormal basis by the full paired site. This gives $\ell\le L$ orthonormal prefix vectors $u_1,\dots,u_\ell$. They are real MPSs represented by the previous isometries and one site index. The Gram matrix to estimate is
$$
 G_{ab}=\sum_{x,z,y} u_a(x)u_b(z)\psi(x,y)\psi(z,y) .
$$
Here $x,z$ are **paired prefixes** and $y$ is the **paired suffix**, unlike the endpoint convention in Sections 3–4. This is a compression of the prefix reduced state to the enlarged space, of trace at most one.

### Estimators independent of ambient dimension

Draw $(x,y)$ from $\psi^2$ and independently $z$ from $u_b^2$. Use
$$
 Y_{ab}=\frac{u_a(x)}{u_b(z)}\frac{\psi(z,y)}{\psi(x,y)} .
 \tag{4}
$$
The mean is $G_{ab}$ and the second moment is at most one: after cancellation the sum for the latter is bounded by $\sum_{x,z,y}u_a(x)^2\psi(z,y)^2=1$. Outcomes with zero denominator have zero probability under exact sampling. For the final vector step, in a full-length enlarged basis use $u_a(x)/\psi(x)$ on $x\sim\psi^2$. This estimates $\langle u_a,\psi\rangle$ with the same second moment bound.

For clarity, clip both types of variable to $[-K,K]$ with $K=20/\tau$. Under exact sampling this biases each mean by at most $1/K$. Use fresh randomness for every sample and query at a given step, conditional on the basis. Total variation error and query failure probability per draw each smaller than $\tau/(1000K)$ cause additional bias at most $4\tau/1000$ by boundedness, treating bad draws arbitrarily in this interval. Implement numerator and denominator queries to relative error $\tau/(1000K)$. Clipping changes by at most $4\tau/1000$ compared with using exact ratios on good draws, regardless of ratio size. Zero denominators on erroneous samples can return zero. Round each clipped value with absolute error at most $\tau/50$ and keep it bounded by $K$. The overall bias is below $\tau/4$.

Consequently $O(K^2\tau^{-2}\log(20 n L^2))$ draws per entry suffice by Hoeffding with a sufficiently large constant. By a conditional union bound, all upper-triangular and final entries have error at most $\tau$ simultaneously with probability at least $9/10$. Fill in the lower triangle by symmetry. Square sampling and values of $u_a$ are available by contracting the explicit rational MPS, evaluating prefix probabilities by contracting two copies, then sampling sequentially. Exact zero weights can be skipped and the positive conditional probabilities rounded to the indicated total variation budget.

### Keeping the prefix small

Keep all vectors if $\ell\le R$. Otherwise select a rational orthonormal basis of an $R$-dimensional subspace maximizing retained trace for the estimated symmetric matrix to additive $2R\tau$. Here is one elementary implementation in the spirit of [Titov's Section 7](https://github.com/DTitovAI/physics-commons-research/blob/ab7e6ba292f23278a37730c1fa12d01e739cc6e9/pc-5539/proof.md). Reduce the off-diagonal Frobenius norm to at most $\tau$ by orthogonal plane rotations. Rotate the largest off-diagonal entry to at most half its size. When still needed it has magnitude at least $\tau/\ell$. A rational grid for $s\in[-1,1]$ using
$$
 (\cos\theta,\sin\theta)=((1-s^2)/(1+s^2),2s/(1+s^2))
$$
contains a sufficient approximation to the annihilating rotation, on a mesh at most $\tau/(100\ell(1+\|\widehat G\|_F))$ for the estimated matrix $\widehat G$. One can search the grid with a rational upper bound on that norm, polynomial even off the success event since entries are clipped. Rotations preserve Frobenius norm and reduce its squared off-diagonal part by at least a $1/\ell^2$ fraction per step. Thus polynomially many exact rational rotations suffice. In the rotated basis retain the $R$ largest diagonal entries. The ignored off-diagonal matrix has operator norm at most $\tau$, giving the stated trace error by the variational characterization of the top eigenvalues.

On the successful event the true trace loss above optimum is at most $2R(\ell+1)\tau\le \xi^2$ since entry errors perturb operator norm by at most $\ell\tau$. An optimal rank-$R$ projection in the enlarged space discards Euclidean norm at most $\xi+S/\sqrt R\le 2\xi$. Indeed, first take a best cut truncation of $\Omega$ and project its prefix into the enlarged space. This does not increase its cut rank and approximates the corresponding projection of $\psi$ to this error. The actual step therefore discards squared norm at most $5\xi^2$. The full subspaces (prefix tensored with remaining sites) are nested, so the squared losses add. There is no multiplication of errors by an inverse Schmidt value.

Use the final overlap estimates as coefficients of the last enlarged basis. This adds squared error at most $L\tau^2\le\xi^2$ orthogonally to the preceding losses. The raw vector is within $\sqrt{5n+1}\,\xi$ of $\psi$. Normalize exactly, costing at most twice this error. Together with $\|\psi-\Omega\|\le\xi$ the distance to $\Omega$ is less than $\epsilon/4$. If the raw vector vanishes on failure return a fixed product state. All basis tensors have polynomial bit length: each new isometry is a product of polynomially many rational rotations with polynomial bit lengths, with denominators cleared using their product. Evaluating amplitudes and probabilities uses the product of such denominators over at most $n$ tensors or their squares. Estimates are rounded to a fixed polynomial-bit grid before the next step.

For general failure probability repeat independently $O(\log(2/\delta))$ times. With probability at least $1-\delta$ a strict majority are within $\epsilon/4$. Output any candidate with more than half the candidates at distance at most $\epsilon/2$, counting itself. Such a candidate exists on that event and is within $3\epsilon/4$ of the target. Distances use contractions of rational tensors and a comparison with one square root from normalization, achievable exactly for rational $\epsilon$. Use any output on failure. This proves assertion 2.

## 6. Checks and references

Run **python -B -I -X utf8 check.py** in this directory using Python's standard library. The [exact tests](check.py) verify the directed-edge encoding, the two density ratios in the congestion argument, the open-to-periodic normalization, and all second moments and means of (4) on a small nonproduct example with zeros. See [output](check_output.txt) and the [work log](log.md). The code tests identities and does not implement the asymptotic polynomial algorithm. Its constants would be large.

The main result here is the MPS construction in (1)–(2). The norm bound is included as a self-contained ingredient. A decomposition of a thermal density into a **mixture** of MPSs, as studied by [Bakshi, Choi and Pilatowsky-Cameo](https://arxiv.org/abs/2602.13386), targets a different representation. The amplitudes here approximate a specified pure vector on doubled sites with the overall sign fixed by the last overlap estimates.
