# A fixed-energy Poisson approximation for Gaussian-divisible hard bands

Partial result for [PC-14869](https://openrsi.foundation/openrsi-physics/commons/p/PC-014869/). We keep the literal scalar cutoff in periodic distance. In particular, the links between successive full blocks are triangular, with deterministic zeros.

## 1. Statement and comparison

Take a real symmetric $N$ by $N$ matrix with independent centered entries up to symmetry. Allowed entries are those at periodic distance at most $W$, including the diagonal. All others vanish. The variances $s_{ij}$ on allowed entries are comparable to $1/W$, every row sums to one in variance, and $\sqrt W H_{ij}$ are uniformly subgaussian. In addition suppose each allowed entry contains an independent centered Gaussian component of variance at least $\gamma/W$ for some fixed $\gamma>0$. Equivalently for our purpose write the upper-triangular entries as independent subgaussian shifts plus independent Gaussians of variance $\gamma/W$, decreasing $\gamma$ if necessary. The shifts have uniform subgaussian bounds at scale $W^{-1/2}$, also by the moment generating function. The distributions may vary with position.

Suppose $W/\log N\to\infty$ and $W^4\log N/N\to0$. Write $\rho_N$ for the expected density divided by $N$, $E$ for any fixed bulk point, $d=\rho_{\rm sc}(E)$, and $\Xi_N=\sum_j\delta_{Nd(\lambda_j-E)}$. For every nonnegative continuous compactly supported $f$,
$$
 \mathbb E e^{-\Xi_N(f)}
 =\exp\left[-\frac{\rho_N(E)}{d}\int(1-e^{-f(x)})dx\right]+o(1).
 \tag{1}
$$
The errors can be taken uniform for $E$ in compact subsets of the bulk. The coefficient is bounded. Thus at each individual energy all subsequential laws are homogeneous Poisson with deterministic intensity, allowing the empty process. In this regime the asserted unit-rate result is equivalent to the purely **one-point** limit $\rho_N(E)\to d$. Neither this last identification nor larger widths are proved here.

**Moving centers.** For every prescribed $E\in(-2,2)$ there is a deterministic sequence $|E_N-E|\le W^{-1/8}$ such that the process centered at $E_N$ converges to the unit-rate Poisson process, with the same scaling $N\rho_{\rm sc}(E)$, where $\rho_{\rm sc}(E)=\sqrt{4-E^2}/(2\pi)$. The centers may depend on the entry laws but are independent of the sample. See Section 5.

For example (1) applies when every allowed entry equals $(\epsilon+g)/\sqrt{2(2W+1)}$ with $\epsilon$ an independent fair sign and $g$ an independent standard normal. All allowed entries then have variance $1/(2W+1)$. The argument covers nonidentically distributed mixtures with comparable variances too.

[Hislop and Krishna](https://arxiv.org/abs/2107.01450) study subsequential Poisson statistics in the localization regime. [Peled et al., Theorems 2–4](https://arxiv.org/pdf/1608.02922) give Wegner, Minami and Gaussian band localization estimates. [Drogin](https://arxiv.org/pdf/2508.05802) obtains sharp localization using conditional fluctuations with a rank-one change for regular full links. [The block Poisson theorem](https://arxiv.org/pdf/2609.23389) identifies the intensity up to a much larger width for the specified Gaussian block model. The argument here gives a direct transfer for irregular Gaussian-divisible **scalar** bands with hard zeros, including their non-Gaussian links. A rank-one radial-direction change on a full vector can fill forbidden entries. We use a less efficient but support-preserving fluctuation and get a uniform fixed-energy approximation to the whole sequence.

## 2. Spectral inputs

A stretch of $W$ consecutive sites contains all symmetric entries. We may reserve an independent GOE of scale $c$ in each diagonal block with the GOE normalized to off-diagonal variance $1/W$. Its diagonal variance is twice the off-diagonal variance, so take $2c^2<\gamma$. Condition on the remainder in using the deformed block estimates of [Peled et al., Theorem 3, Eq. (1.22)](https://arxiv.org/pdf/1608.02922#page=9). For $k$ full blocks with any deterministic real symmetric deformation and interval $I$ they imply
$$
 \mathbb E (N_I)_{\underline m}\le(CkW |I|)^m
 \qquad (m=1,2),
$$
where the underline denotes falling factorial. In particular a single deformed block $D$ has
$$
 \Pr(\|D^{-1}\|_{\rm F}>C_1 W)\le 1/10
 \tag{2}
$$
for large enough $C_1$, uniformly in the deformation. Indeed exclude eigenvalues within $a/W$ of zero at cost $O(a)$ and integrate $x^{-2}$ against the expected counting measure outside this region, giving at most $CW^2/a$ for the expected truncated squared norm.

We also use a local bound on the expected spectral weight of any full block $B$ in a larger matrix, $\mathbb E\operatorname{Tr}(1_B 1_I(H))\le CW|I|$. Here is a proof using the same single-block estimate. At real energy $x$ the compressed resolvent is the inverse of $A_B-x$ plus a real symmetric deformation by Schur complementation (the deformation is inside the inverse). For rigor, split off an independent common Gaussian shift $uI_B$ from $A_B$, leaving a smaller independent GOE there. At fixed exterior and remaining $A_B$, the $u$-averaged block spectral density at $x$ is the sum of the shift density at the negatives of the Schur eigenvalues at $u=0$. Indeed, away from the finitely many exterior poles the Schur eigenvalues decrease with slopes at most $-1$ in $x$. At a zero the absolute reciprocal slope is the eigenvector mass on $B$, by solving for the exterior component and normalizing. Changing variables in $u$ cancels this mass. Coincidences are negligible by the remaining GOE density, or one can use analytic branches with multiplicities. An exterior pole can carry weight at a fixed energy only on a null set of shifts. The eigenvalue branches of $H+u1_B$ are monotone, with derivative their block mass, so flat portions contribute zero. Now apply the single-block bound to the sum against the shift density. For a shorter strip on the ring enlarge it to full blocks. This gives $\sup\rho_N\le C$ by a cover.

The full expected density is smooth. Reserving a scalar shift of variance $c_1/(NW)$ from the independent diagonal Gaussians leaves enough independent diagonal variance for the preceding local estimate (split the diagonal Gaussian power in two before reserving its mean). Convolution against the scalar Gaussian therefore gives
$$
 \|\rho_N'\|_\infty\le C\sqrt{NW}.
 \tag{3}
$$

## 3. A hard-band fractional moment estimate

Cut to an open segment comprising whole $W$-blocks. Denote its block diagonal by $A_j$ and its upper links by $B_j$. For two different blocks $a<b$ we claim, for some fixed $s\in(0,1/2)$,
$$
 \mathbb E\|G_{ab}(z)\|^s\le C W^C\exp[-c(b-a)/W^3],
 \qquad G(z)=(H-z)^{-1},\quad\Im z\ge0. \tag{4}
$$

At real $x$ eliminate all exterior blocks first. This gives independent (after conditioning) additive endpoint shifts with no need for bounds on them. Relabel the remaining blocks $1,\ldots,k$ and incorporate $-x$ into the diagonals. Define
$$
 D_1=A_1,\qquad R_j=B_j^\top D_j^{-1}B_j,\qquad
 D_{j+1}=A_{j+1}-R_j.
$$
All required inverses exist almost surely by absolute continuity. The end-to-end Green block is, up to sign, $D_1^{-1}B_1 D_2^{-1}\cdots B_{k-1}D_k^{-1}$. Its norm $X$ has $\mathbb E X^{2s}\le CW^C$ by eliminating the middle and applying the two-block Wegner bound at zero, since the operator norm is bounded by the reciprocal spectral distance there.

Condition on the nongeneric parts of all entries, meaning all randomness except independent GOEs of scale $c$ on diagonal blocks and independent Gaussians of variance $\gamma/W$ on allowed link entries. Let $A^0_j,B^0_j$ denote their respective fixed shifts. In addition condition on all $D_j$ and directions $\Theta_j=B_j/\|B_j\|_{\rm F}$ in the **allowed coordinate subspaces**. Write $\mathcal F$ for this conditioning. The radii $r_j=\|B_j\|_{\rm F}$ are conditionally independent. The change from the $A$'s to the $D$'s has triangular Jacobian one. For a given $j$, suppress subscripts and write $R(r)=r^2\Theta^\top D_j^{-1}\Theta$. The conditional radial density is proportional to
$$
 r^{h-1}\exp\left\{
 -\frac{W}{2\gamma}\|r\Theta-B^0_j\|_{\rm F}^2
 -\frac{W}{4c^2}\|D_{j+1}+R(r)-A^0_{j+1}\|_{\rm F}^2
 \right\},
$$
where $h\le W^2$ counts allowed link entries. Also $X=C(\mathcal F)\prod r_j$.

Call a link good when
$$
 \|B_j\|\le C_2,\quad \|D_j^{-1}\|_{\rm F}\le C_1W,\quad
 \|A_{j+1}-A^0_{j+1}\|_{\rm F}\le C_2\sqrt W.
$$
Write $p_j=\Pr(\text{good }j\mid\mathcal F)$. Goodness implies $\|R_j\|_{\rm F}\le C W$. For $t=W^{-3/2}/4$ replace $r$ by $(1\pm t)r$. The sum of the two log densities minus twice the original is bounded **below** by $-C$ on the good set. Indeed the power gives $(h-1)\log(1-t^2)$. The link cost changes in the centered second difference by $O(W t^2 r^2)$. In the diagonal cost the displacements are $(\pm 2t+t^2)R$, so the loss is at most
$$
 CWt^2\big(\|R\|_{\rm F}^2+
 \|A_{j+1}-A^0_{j+1}\|_{\rm F}\|R\|_{\rm F}\big)=O(1).
$$
In particular, at least one of the changed densities dominates a fixed multiple of the original.

For the conditional mean $\mu$ of $r^s$, on the good set either $|r^s-\mu|\ge c_s t\mu$ or both rescaled points obey this inequality for sufficiently small fixed $c_s>0$. This follows by the mean value theorem. On the latter subset split by which density dominates and change variables. The Jacobians are bounded below and each map is injective, so the conditional variance is at least $c t^2 p_j\mu^2$. Multiplying the corresponding conditional moment inequalities yields
$$
 \mathbb E[X^s\mid\mathcal F]\le
 \exp(-c t^2\sum_j p_j)\sqrt{\mathbb E[X^{2s}\mid\mathcal F]}.
$$

By Cauchy–Schwarz and conditional Jensen the remaining exponential factor after averaging is bounded by
$$
 \left(\mathbb E\exp[-2ct^2\sum_j1_{\text{good }j}]\right)^{1/2}.
$$
Here use just the odd links. Given all original blocks strictly before diagonal $j$ (including incoming link), the event has probability bounded below by a fixed constant. For the inverse use (2) conditionally on the past and diagonal shifts, for the centered GOE use its second moment, and for $B_j$ use the uniform subgaussian operator bound. The latter follows by a $1/4$-net on each unit sphere of cardinality at most $9^W$, since each fixed bilinear pairing has tail $2e^{-cWu^2}$ at threshold $u$. This argument averages the link shifts again. Exterior shifts can be kept conditioned throughout. Odd links have disjoint fresh variables, so successive conditioning bounds the expectation by $\exp[-c't^2(k-1)]$. This proves (4) on the real line.

For the upper half-plane apply the Poisson majorant to $|G_{ij}(z)|^s$ entrywise and sum, allowing polynomial losses in $W$. For a fixed matrix this follows by subharmonicity on half-planes above height $\epsilon$ and then dominated convergence as $\epsilon\downarrow0$, using the finite spectral sum of $|\lambda-x|^{-s}$ near the real poles.

## 4. From block independence to (1)

Split the ring into consecutive independent open pieces by deleting the crossing entries. Use pieces of length $m$ rounded to whole $W$-blocks where
$$
 W^4\log N\ll m\ll N.
$$
Use as many length-$m$ pieces as fit and treat the leftover of size less than $m$ separately. Keep it disconnected from the others. Compare the resolvents of the ring and the cut matrix at $z=E+(u+iv)/(Nd)$ for fixed real $u$ and $v>0$. We compare normalized traces with normalization $1/(Nd)$.

Discard the leftover and boundary strips of thickness $R=C_3W^4\log N$ in each piece. Their expected normalized imaginary trace contribution for the ring and full pieces is $O(m/N+R/m)$ by the local Wegner estimate integrated against the resolvent kernel. For the cut leftover no estimate is needed since we drop the whole leftover process. For an interior diagonal entry the resolvent identity involves a cut resolvent from its site to one of its two boundary blocks. By (4) each such entry has fractional moment at most $CW^C\exp(-cR/W^4)$ up to constants. The other resolvent is bounded by $O(N)$, and the removed entries have bounded moments. Hence the difference's $s/2$ moment is at most $N^C e^{-c'R/W^4}$ by Cauchy–Schwarz and summing over at most $N^2$ pairs. Its first moment has the same form since the difference is deterministically $O(N)$. Choose $C_3$ large. This proves vanishing expected absolute error of the scaled imaginary trace versus the sum over full pieces.

In point-process variables these are integrals of $v/((x-u)^2+v^2)$. The comparison extends in mean absolute error to continuous compactly supported functions by $L^1$ approximation with linear combinations of these kernels, using their approximate-identity property and Riemann sums of translates. Both mean measures have uniformly bounded densities by Wegner. By (3) the mean of the ring against any such function $g$ equals $(\rho_N(E)/d)\int g+o(1)$.

For each open piece the expected count on the scaled support is $O(m/N)$, and its second factorial moment is $O((m/N)^2)$ by Section 2. Its Laplace functional differs from one minus its mean against $1-e^{-f}$ by at most this latter error, by the elementary product expansion bounds for numbers in $[0,1]$. Taking the product over independent pieces and using the mean comparison proves (1). Subsequence and equivalence claims follow by compactness of the bounded intensities and uniqueness of Laplace functionals.

## 5. Unit intensity at nearby deterministic centers

Here is a coarse density estimate that avoids any regularity assumption on the profile beyond the ones stated. Set $z=E+i\eta$ with $\eta=W^{-2/15}$, $g_i=G_{ii}(z)$ and $m$ the solution of $-1/m=z+m$ with positive imaginary part. Uniformly on compact bulk subsets, $|m|\le1-c\eta$ by imaginary parts and $\Im m/\pi\to\rho_{\rm sc}(E)$ by the quadratic formula. The Schur equation has the form
$$
 -1/g_i=z+\sum_j s_{ij}g_j+\epsilon_i,\qquad
 \mathbb E|\epsilon_i|^2\le C/(W\eta^2).
$$
Indeed the deleted row vector $h$ is independent of the minor resolvent $G^{(i)}$. Conditionally the quadratic form $h^\top G^{(i)}h$ differs from its mean in mean square by at most $CW^{-2}\sum_{j,k\in J_i}|G^{(i)}_{jk}|^2\le C/(W\eta^2)$, by pairing indices and using bounded fourth moments after scaling. Here $J_i$ is the allowed off-diagonal row support. Replacing the minor diagonal by $g_j$ costs at most
$$
 (C/W)\sum_{j\ne i}|G_{ij}|^2/|g_i|\le C/(W\eta)
$$
by the minor identity and $\sum_j|G_{ij}|^2=\Im g_i/\eta$. The missing diagonal weight and the matrix diagonal itself obey the same mean-square budget.

Put $u_i=|g_i-m|/\sqrt{\Im g_i}$. When $|\epsilon_i|\le\eta$, the imaginary part of $-1/g_i$ dominates $\sum_j s_{ij}\Im g_j$ and is always at least $\eta$ by the original Schur formula. Subtracting the scalar equation, multiplying by $|g_i m|/\sqrt{\Im g_i}$ and using Cauchy–Schwarz gives
$$
 u_i\le |m|\left(\sum_j s_{ij}u_j^2\right)^{1/2}
      +|\epsilon_i|/\sqrt{\eta}.
$$
On the bad event use $u_i^2\le C(1+\|He_i\|^2)/\eta$ with $e_i$ here the coordinate vector. Indeed $|g_i|^2/\Im g_i\le1/\eta$, and Jensen on the local spectral measure gives $1/\Im g_i\le(\|(H-E)e_i\|^2+\eta^2)/\eta$. The row squared norm above a sufficiently large constant has exponentially small tail expectation $O(e^{-cW})$, by independence and a uniform exponential moment for $W H_{ij}^2$. The bad-event probability is $O(1/(W\eta^4))$ by the preceding mean-square bound.

Take the joint root mean square over uniform site and randomness. Since $s$ is doubly stochastic, the first term contributes at most $|m|\|u\|_2$ and the two errors together at most $CW^{-1/2}\eta^{-5/2}$. Therefore
$$
 \|u\|_2\le CW^{-1/2}\eta^{-7/2}=O(W^{-1/30}).
$$
By the density bound in Section 2 the site-averaged expectation of $\Im g_i$ is bounded. Thus Cauchy–Schwarz gives
$$
 \int\frac{\eta\,\rho_N(x)}{\pi((x-E)^2+\eta^2)}\,dx
 =\rho_{\rm sc}(E)+o(1).
$$
The mass outside $|x-E|\le W^{-1/8}$ is $O(\eta W^{1/8})=o(1)$, again using bounded density. The normalized weighted average on the remaining interval equals $\rho_N(E_N)$ for some deterministic point there by continuity. Now (1) uniformly in energy proves the claim, since changing the scaling factor by a ratio tending to one has vanishing effect on continuous compact tests under the mean density bound. This selection argument cannot fix $E_N=E$.

Run `python -I -B check.py` with NumPy and SciPy. [Output](output.txt) tests the exact block recursion and radial change on triangular links. The program does not estimate the limiting intensity.
