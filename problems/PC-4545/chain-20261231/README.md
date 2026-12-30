# PC-4545 · Poisson bulk ratios with exceptionally large normalized minimum ratios

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Partial result for [PC-4545](https://openrsi.foundation/openrsi-physics/commons/p/PC-004545/). This extends the fixed-length calculation [#5441](https://github.com/OpenRSI-Foundation/physics-commons/issues/5441) into joint length/disorder limits. The main point concerns **the difference between two closed-system diagnostics**. A locally Poisson spectrum can have much less extreme minimum ratios than independent spacings predict, even with interactions present. There is also an upper bound on penetration from a boundary bath throughout a growing length range.

Use even $L$, independent $b_i$ uniform on $[-1,1]$, $n_i=S_i^z+1/2$, and
$$
 H/W=D+zV,\qquad D=\sum b_i(n_i-1/2),\quad
 V=\sum_{i=1}^{L-1}\mathbf S_i\cdot\mathbf S_{i+1},\qquad z=1/W.
$$
As in [Morningstar et al.](https://arxiv.org/abs/2107.05642), take the half-filled sector for closed-system level statistics and all sectors for the bath. For sorted levels write $r_i$ for smaller divided by larger of the two gaps adjacent to level $i$. Let $\bar r$ and $R$ be their sample mean and minimum, using the full sector or its middle fifth (omit endpoints). Write $D_L=\binom L{L/2}$. The reference $R_{\rm P}$ is the expected minimum for the corresponding count of independent exponential spacings, with ratios formed from adjacent spacings. This reference is $\Theta(1/D_L)$: for one pair the probability of ratio below $u\in[0,1]$ is $2u/(1+u)$, so use the union bound below and disjoint pairs above for the expected minimum.

Write $Q$ for the largest end-to-end quantum mutual information over eigenstates, in nats. Write $G$ for the smallest nonzero decay rate divided by $\gamma$, in the limit $\gamma\downarrow0$ at each finite size, with generator
$$
 -i[H,\cdot]+\gamma\sum_{a=X,Y,Z}(a_1\,\cdot\,a_1-\cdot).
$$

## Results

For any deterministic disorder sequence with $\log W\ge20\sqrt L$,

1. $\bar r\to2\log 2-1$ in probability and in mean.
2. With probability tending to one, $Q\le e^{-L}$ and $4^L G\le e^{-L}$. This also bounds any fixed interior quantile eventually, including the 80th percentile. The information bound even holds over the full space.
3. In the subrange $\log W\ge3L/\log L$,
$$
 \Pr\{R/R_{\rm P}\ge \exp(L^{0.29})\}\longrightarrow1.
$$
If $\log W\ge cL$ for any fixed $c>0$, replace $L^{0.29}$ by $c'(c)L$ for some $c'(c)>0$. In particular the disorder mean of the normalized minimum also diverges.

All logarithms are natural. Item 3 holds for the *minimum over the entire sector*, so excluding spectral edges need not be used to obtain this separation. These statements do not locate neighboring-size crossings. Neither the weak coupling limit nor this joint strong-disorder limit proves stability against finite, isolated thermal inclusions at fixed disorder.

## 1. A globally smooth, finite-range diagonal approximation

We give details since estimates at ordinary energy resolution do not imply estimates for extreme spacings. For items 1–2 choose $k=\lfloor\sqrt L\rfloor$. For item 3 take $k=\lfloor(\log L)/2\rfloor$, or a fixed integer $k$ with $(k+1)c>2$ for the exponential variant. Set $g=L^{-4}3^{-k}$. With probability $1-O(L^{-3})$, every nonzero vector $v$ with entries $0,\pm1$ supported on an interval of length at most $k+1$ has $|v\cdot b|\ge g$. Indeed there are at most $L3^{k+1}$ vectors and one can condition on all fields except a nonzero component.

Expand in tensor words in $1,Z,S^+,S^-$. Use the sum over words of the supremum of each coefficient plus the sum of the suprema of its field derivatives on the entire cube. This norm is submultiplicative by the product rule and the one-site multiplication table. Word projections contract it. For an off-diagonal word of weight $v$ under $[D,\cdot]$, use the regularized reciprocal $\chi((v\cdot b)/g)/(v\cdot b)$ where $\chi$ is smooth, even, zero on $[-1/2,1/2]$, one outside $(-1,1)$, and between zero and one. Division costs at most $C L g^{-2}$. On the good event it is exact at the orders where used.

Start with $A=zV$. At order $j=1,\dots,k$, let $F_j$ be the off-diagonal part of $[z^j]A$ and let $S_j$ result from regularized division of $F_j$. Conjugate by $\exp(z^j S_j)$, keeping $D$ separate. To define the recurrence on the entire cube, use the formal assignment $[S_j,D]=-F_j$ in that step, also in the innermost bracket of higher commutators with $D$. Thus
$$
 A_{\rm new}=e^{B}A-z^j\sum_{p\ge0}\frac{B^p}{(p+1)!}F_j,\qquad
 B=z^j\,{\rm ad}_{S_j}.
$$
Here $S_j$ is anti-Hermitian at real fields. The assignment is the actual conjugation throughout the good event. Retain the supporting interval of each contribution, including all field dependencies. Each degree-$r$ term is local to at most $r+1$ consecutive sites by induction: disjoint commutators vanish, division depends only on fields in the interval, and the union of overlapping intervals of lengths $a+1,b+1$ has length at most $a+b+1$. Particle number is preserved.

For a large absolute $C_0$ let $\rho=g^2/(C_0 L^4)$. Write $U$ for the sum of coefficient norms weighted by $\rho^r$ over degrees. Initially $U\le C L\rho$. Removing $z^j F_j$ costs no increase, and $\rho^j\|S_j\|\le CLg^{-2}U$. Hence $U_{\rm new}\le U+C' Lg^{-2}U^2$ while $Lg^{-2}U$ is small. Iteration for $k\le L$ gives $U\le2CL\rho$. Also $\sum_j\rho^j\|S_j\|\le C''k L^2g^{-2}\rho=O(L^{-1})$. Consequently the product rotation $U_z$ and its inverse have bounded weighted norms. The same is true of any rotated fixed-site Pauli or product of two such Paulis.

The truncated diagonal energies on the full cube are
$$
 E_x=\sum_i b_i(x_i-1/2)+P_x(b),\qquad
 \|P_x\|_{C^1}\le C Lz
$$
by summing degrees one to $k$ at $z<\rho$. Each correction is a sum of functions of the fields and bits in intervals of diameter at most $k$. On the good event the rotated Hamiltonian differs from this diagonal by at most $C L\rho(z/\rho)^{k+1}$ in operator norm. In the first regime $\log(\rho/z)\ge(20-2\log 3-o(1))\sqrt L$, giving error below $e^{-16L}$. For either choice in item 3 the error is below $e^{-1.45L}$ eventually. These bounds apply also to ordered energies by the min-max principle.

## 2. The two end probes

Use the first regime here. For distinct labels, $E_x-E_y$ has a derivative of absolute value at least $1/2$ and constant sign in a field where they differ, everywhere on the cube. A union bound over at most $4^L$ pairs excludes spacings below $e^{-2L}$ with probability $1-O(4^Le^{-2L})$. Thus on events of probability tending to one each eigenvector is within $O(e^{-14L})$ of its rotated product label $U_z^{-1}|x\rangle$, up to phase. This follows by projecting the rotated eigenvalue equation off that label.

The rotated operators $U_z a_i U_z^{-1}$ through order $k$ have support within distance $k$ of $i$ by the commutator argument. Their tails are $O((z/\rho)^{k+1})$. The two end expansions have disjoint supports. All connected bipartite end Pauli correlations are therefore $O(e^{-14L})$ in all eigenvectors, by factorization on product labels. Pauli expansion gives the same trace distance order between the two-end state and the product of its marginals. Finite-dimensional entropy continuity gives $Q\le e^{-L}$.

Every matrix element of a left boundary Pauli between eigenvectors with different last label bits is $O(e^{-14L})$. For the zero-frequency block of the Hamiltonian commutator take the traceless diagonal test function $f_x=(-1)^{x_L}$. The positive first-order dissipation form is
$$
 \frac{1}{2\cdot2^L}\sum_{a=X,Y,Z}\sum_{x,y}
 |(a_1)_{xy}|^2 |f_x-f_y|^2=O(2^Le^{-28L}).
$$
Its norm denominator is one in normalized trace. The block has only scalar kernel: an operator commuting with all boundary Paulis acts trivially there, and commutation with $H$ then requires commutation with all three Paulis on the next site by comparing the exchange coefficients. Iterate. First-order perturbation of the semisimple zero eigenvalue gives a genuine decay branch at the smallest positive compressed eigenvalue (eliminate the invertible complement at fixed size). Thus the full generator's $G$ is at most this quotient, whether or not another frequency is slower. No lower bound from the zero block is being used.

## 3. Bulk point processes and the sample mean

We adapt the factorial-moment strategy of the [local REM theorem](https://arxiv.org/abs/cond-mat/0501760) to balanced signed sums with the smooth, label-dependent shifts above. Use the regularized $E_x$ globally, without conditioning on the good event. Set $s=\sqrt{L/12}$, $N=D_L$, and write $\phi$ for standard normal density. Near any fixed $u\ne0$,
$$
 \sum_x \delta_{N(E_x/s-u)}
$$
converges locally to a Poisson process of intensity $\phi(u)$. At two centers $u,v$ with $uv\ne0$ and $|u|\ne|v|$ the limits are independent.

Here are the details for a fixed factorial order $r$ (also allowing prescribed points at either center). Form the matrix with rows $2x-1$ for the distinct chosen balanced labels. For any $d$ independent rows there is a nonsingular $d$-column minor with inverse bounded in terms of $r$ alone. Conditioning off its columns and using the derivative bound, the raw energies of these rows have bounded joint density, since the map is an invertible linear map plus a uniformly small Lipschitz perturbation. This costs at most $C_r(s/N)^d$ for bounded microscopic windows.

Rank $d<r$ contributes negligibly. Opposite rows cannot both lie in the prescribed windows by the exclusion of opposite macroscopic centers. Without repeated or opposite rows some sign pattern is missing among the columns of the $d$ basis rows. Otherwise a dependent sign row would be a linear combination taking only signs on the entire sign cube. Squaring and comparing multilinear coefficients forces just one coefficient $\pm1$. There are only finitely many possible dependence coefficients for fixed $r$, obtained from a sign minor. Thus at most $C_r(2^d-1)^L$ such tuples occur, negligible after multiplication by the preceding bound.

Among full-rank tuples the ones with any column frequency differing from $2^{-r}$ by more than $L^{-1/4}$ number at most $C_r 2^{rL}\exp(-c_r\sqrt L)$ by counting all unrestricted sign arrays. These also contribute negligibly. For the other tuples the normalized unshifted sums have joint density converging uniformly to the independent Gaussian density. Indeed their characteristic function is a product of $\operatorname{sinc}(\sigma\cdot t/(2s))$ over columns $\sigma$, tending to $\exp(-|t|^2/2)$ since the sign Gram matrix divided by $L$ tends to identity. Choose $r$ independent sign columns, each occurring at least $c_r L$ times. In those linear coordinates the product is dominated by a product of powers $|\operatorname{sinc}(w/(2s))|^{c_rL}$. These have uniformly negligible integral tails by the Gaussian bound for argument at most one, a strict maximum below one on $[1,2]$, and the inverse-argument bound beyond two. Fourier inversion proves the assertion.

The small shifts preserve this density approximation even on microscopic scales. Condition off one invertible minor. For a specified raw output, the linear inverse in these coordinates shifts by $O_r(Lz)$ and the relative Jacobian changes by $O_r(Lz)$. Inside the cube farther than this distance from the faces the perturbed inverse exists by contraction, and outside the enlarged cube it cannot exist. The exceptional boundary layer has probability $O_r(Lz)$ under the other fields: a second disjoint copy of the minor gives the linear inverse bounded density in the bounded enlarged cube. After rescaling the density error is $O_r(s^r Lz)=o(1)$. This argument needs no comparison of $Lz$ with the microscopic spacing.

Integrating the densities on the windows and summing the $N^r(1+o(1))$ ordinary tuples gives the joint Poisson factorial moments on disjoint intervals. The Poisson law is moment determinate. Passing to the actual spectrum uses the uniform $e^{-16L}$ ordered error on the good event, negligible at scale $N/s$, and the lack of fixed boundary atoms in the limits.

For clarity, the passage from local convergence to the average ratio uses bounded truncations. For an interval $I$ of macroscopic centers, integrate over $u\in I$ the sum of the ratios at points in the microscopic window $[0,1]$ based at $u$, dropping points missing either neighbor within microscopic distance $M$ and truncating the sum at $K$. This bounded local functional has converging expectation for almost every $u$ and converging joint expectation to the product for almost every pair. Its integral therefore concentrates. The same argument applies to counts. Removing $K$ is justified first for regularized counts on compact intervals away from zero by the uniform second moment bounds above. For the actual levels use domination by counts in $[-1,2]$ on the good event, and bound the integral over all centers by one on its complement. As $M\to\infty$ the discarded mass vanishes: inside a compact interval of length $B$ at most $BN/M+2$ gaps longer than $M/N$ can meet it, each affecting at most two points. Alternatively take the increasing local limits for the Poisson expectations and their missing count. The integral counts each interior point with weight $1/N$ up to boundary strips, negligible by the bounded one-point density from the same argument. The expected score per Poisson point is $2\log 2-1$ from two independent exponential neighbors. This follows by conditioning a point in an infinitesimal interval, leaving both disjoint half-lines Poisson.

Thus counts on such intervals divided by $N$ converge to their Gaussian mass, and sums of ratios divided by $N$ to that mass times $2\log 2-1$. Exhaust the line except zero by compact intervals and use the total count $N$ to handle the rest. For the middle fifth use fixed Gaussian quantiles $0.4,0.6$ and the converging counts to replace them by sample ranks. Boundedness also gives convergence of the means.

## 4. An estimate for the most unequal neighboring gaps

Here use the shorter truncation order for item 3. Set $B=2k+1$ and
$$
 A=4^L(1-2^{-B-1})^{\lfloor L/B\rfloor}.
$$
There are at most $A$ distinct **functions of the fields** among all ordered energy differences of the regularized labels. Partition into disjoint $B$-blocks. When the labels agree everywhere on a block, changing its center bit in both leaves their difference unchanged: every affected energy term is supported entirely in the block. Set that common bit to zero. This removes $2^{B-1}$ of the $4^B$ possible paired patterns per block. The argument can leave the half-filled sector for counting functions. Distinct original labels still differ at some site after canonicalization, giving the same derivative bound as before. Thus
$$
 \Pr\{\text{some absolute gap below }d\}\le CAd .
$$

If the larger of the two adjacent gaps is at most $T=A^{-1/2}$, a ratio below $u$ costs at most $CAuT$ in probability. For larger gaps, consider dyadic bins $t\le\text{larger gap}<2t$ starting at $T$. Suppose first the larger gap is on the right. For the close pair $x,y$ on the left, choose a site $i$ where the labels differ. Condition on all fields but $b_i$. Group labels by all bits within distance $k$ of $i$. Within any group all differences are independent of $b_i$ since every energy term involving this field sees only those bits. Both labels of the close pair must have rightward empty space at least $t$ within their respective groups. Indeed they belong to different groups, are consecutive, and the following gap is at least $t$. In each group the number of such labels, including a possible last label, is at most $1+CL/t$ by the total span. The candidate lists are fixed under this conditioning. Ties have probability zero by the derivative argument. For each pair with opposite bits at $i$, the probability of energy difference at most $2ut$ is bounded by $Cut$. There are at most $2^B$ groups. Summing over sites, both orientations and bins up to the spectral span gives
$$
 \Pr\{R_{\rm reg}<u\}\le C u\big(AT+4^B L^3/T\big)
 \le C u\,4^B L^3\sqrt A.
$$
The two empty-space constraints are important. Counting all label pairs independently loses the gain.

The regularized minimum spacing exceeds $e^{-1.42L}$ with high probability by $4^L e^{-1.42L}=o(1)$. Consequently all true gaps differ by a uniformly vanishing relative error on a high-probability event. Put $u=2e^{L^{0.29}}R_{\rm P}$. The bound vanishes since
$$
 \log(2^L/\sqrt A)\ge 2^{-B-2}\lfloor L/B\rfloor
 \gtrsim L^{1-\log 2}/\log L.
$$
For fixed $k$ this log gain is at least a positive constant times $L$, giving the last assertion by choosing $c'(c)$ smaller. This proves item 3.

## Interpretation and checks

The minimum statistic can grow relative to its Poisson benchmark because many pairs share the same energy-difference function to high accuracy. A Poisson bulk limit alone cannot calibrate that statistic. The argument uses the Hamiltonian and the weak-coupling scaling in [Morningstar et al., sections III–V](https://arxiv.org/abs/2107.05642) and the questions in the [MBL review](https://arxiv.org/abs/2403.07111). The regularized finite-order elimination is related to [our earlier PC-4544 construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/5439). This derivation does not require a thermodynamic many-body localization ansatz. It also gives no replacement rule for a finite isolated bath, no matching asymptotic exponent for $R$, and no finite-$W$ crossing order.

Run `python -I -B check.py` with Python 3. The finite tests check the two combinatorial steps of section 4 and the difference between the pooled and extreme statistics on an additive spectrum. They cannot test the asymptotic disorder thresholds.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
