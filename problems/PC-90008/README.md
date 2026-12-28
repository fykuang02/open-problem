# Linear time is necessary and sufficient for extensive feedback gain in the integrable Ising chain

**Partial result for [PC-90008](https://github.com/OpenRSI-Foundation/physics-commons/issues/297).** Fix the specified open chain at $g=0$, $h/J=1.05$, $\delta h/J=0.17$, $4\mid N$, $m=N/4$. The expectation averages independent unbiased quasiparticle occupations and then the actual Born record of $X$ measurements on the first $k$ spins. The controlled subsystem $B$ consists of the last $m$ spins, isolated before feedback. Both the protocol and the stopping time may use the whole record and the occupation label.

**Theorem.** For every sequence $JT_N=o(N)$,

$$
\sup_{0\le k\le 3m}\frac{\mathbb E\,\mathcal W_{T_N}(\rho_{B|x},H_B)}{Jm}\longrightarrow0.
\tag{1}
$$

Conversely, with $C=21\pi$ and $JT_N\ge CN$,

$$
\sup_{0\le a\le 3/4}|G_{N,T_N}(a,0)-G_N(a,0)|\longrightarrow0.
\tag{2}
$$

Here $G$ is the additional work with the record relative to optimizing without the record, divided by $Jm$ and averaged over eigenstates. Both optimizations must be compared with the same duration bound. The error in (2) is $O((\log N)^{-1/6})$. For every fixed $a>0$ in the allowed range, (2) gives $\liminf G_{N,T_N}(a,0)\ge a^2/5120$ by [Titov, #312](https://github.com/OpenRSI-Foundation/physics-commons/issues/312). Conversely any positive liminf requires $\liminf JT_N/N>0$ by (1) along subsequences. At $a=0$ the gain is zero.

[Zhang and Cui, #1474](https://github.com/OpenRSI-Foundation/physics-commons/issues/1474) already proved (1) for $JT_N=o(\log N/\log\log N)$, hence the infinite fixed-time threshold. The change here is to control entropy **per spin** on disjoint blocks at every sublinear scale. For sufficiency we distribute unequal Gaussian mode entropies evenly between blocks and use unrestricted passivation on slowly growing blocks in parallel. The constant $C$ is a sufficient bound. Neither a best prefactor nor a threshold at $g=0.5J$ is claimed.

## 1. Entropy after measuring a macroscopic prefix

Use units $J=1$. We state precisely the inputs from [Zhang and Cui, proof sections 1–4, (6) and (8)](https://github.com/DelicateNorman/pc-90008/blob/1dd50c23faad9fac3101019175f5cf4d3acfea3c/proof.md). Use Majoranas $a_j=(\prod_{\ell<j} X_\ell)Z_j$ and $b_j=(\prod_{\ell<j} X_\ell)Y_j$. Their mixed covariance $R_{ij}=\langle i a_i b_j\rangle$ is $U\operatorname{diag}(\sigma)V^\top$, with $U,V$ the real singular vectors of the lower bidiagonal matrix with diagonal $(1.22,1.05,\ldots,1.05)$ and subdiagonal $-1$. The $\sigma$ are independent uniform signs. Write $F$ for all unmeasured spins and $D=\operatorname{diag}(x)$ on the prefix $A$. With

$$
\begin{pmatrix}P&Q\\ C_0&E\end{pmatrix}
=\operatorname{diag}(-D,I)R,
\qquad S=E+C_0(I-P)^{-1}Q,
$$

the record has probability $2^{-k}\det(I-P)$ and $S$ is the conditional covariance on $F$ for positive-probability records. These identities follow by inserting the projectors into Wick determinants. The conditional spin state on any interval $I\subset B$ has Gaussian product spectrum with biases equal in magnitude to the singular values of $S_{II}$. Parity kills odd expectations and the preceding Jordan–Wigner string cancels in even products. See also [Bravyi, fermionic linear optics](https://arxiv.org/abs/quant-ph/0404180).

For each **fixed** positive integer $L$, define

$$
S^{(L)}=\frac1L\sum_{j=0}^{L-1}
\left(E+\sum_{\ell=1}^{j} C_0 P^{\ell-1}Q\right).
$$

The two estimates used below are

$$
\mathbb E\|S-S^{(L)}\|_F^2\le k/L,\qquad
\sup_{i,j\in F}\mathbb E|S^{(L)}_{ij}|^2\le C_L/N.
\tag{3}
$$

Here the norm is Frobenius and $C_L$ is independent of $N,k$. For context, the first bound in #1474 uses $Z=(I-P)^{-1}Q$ and $\mathbb E\|Z\|_F^2\le k$ by cancellation of the determinant against diagonal cofactors. The squared errors $\|C_0 P^j Z\|_F^2$ telescope. For the second, the squared matrix element of a path with $\ell$ prefix visits contains $2\ell$ internal positions. If $v$ labels occur and $t$ have odd multiplicity, the record moment supplies a determinant of size $t$. The $2\ell+2+t$ covariance factors in each expanded term have product moment bounded in absolute value by $O_L(N^{-\ell-1-t/2})$ by flat singular vectors and sign moments. There are $O_L(N^v)$ choices and $2v-t\le 2\ell$. Keeping $L$ fixed allows the full $1/N$ power. No convergence rate in $L$ for this second bound is required.

Let $\mathcal I$ partition $B$ into intervals of lengths at most $b$. Put $d_I=|I|\log2-S_{\rm vN}(\rho_{I|x})$. A binary bias $\nu$ costs at most $\nu^2$ in entropy deficit by $\log u\le u-1$ applied to its likelihood ratio against a fair bit. Thus $d_I\le\|S_{II}\|_F^2$. Disjointness and (3) give

$$
\frac1m\sum_{I\in\mathcal I}\mathbb E d_I
\le \frac{2k}{mL}+\frac{2 C_L}{mN}\sum_I |I|^2
\le \frac6L+\frac{2 C_L b}N .
\tag{4}
$$

For every $b=o(N)$ the left side vanishes uniformly in $k$, by sending $N\to\infty$ first and $L\to\infty$ second. This allows diverging absolute entropy deficits on individual blocks.

## 2. A controller on a sublinear time scale

Let $H_I$ contain the terms of $H_B$ internal to $I$. Its single-mode energies are $\pm s_j$ with $s_j$ the singular values of $1.05 I_{\rm id}-\text{lower shift}$, in $[0.05,2.05]$. Therefore

$$
\log(2^{-|I|}\operatorname{Tr}e^{\pm\beta H_I})\le D_0\beta^2|I|/2,\qquad D_0=2.05^2,
$$

by $\log\cosh u\le u^2/2$. Relative entropy against the two Gibbs states and minimization over $\beta>0$ show that every unitary conjugate of $\rho_{I|x}$ has absolute energy at most $\sqrt{2D_0 |I|d_I}$. The same applies to the initial state.

Compare the actual protocol with evolution obtained by deleting all interblock bonds, including their control terms. The latter is a product of block unitaries even if the initial state is entangled. Its mean decrease of $\sum_I H_I$, divided by $m$, is at most $2\sqrt{2D_0\sum_I \mathbb E d_I/m}$ by Cauchy–Schwarz.

For completeness, the cost of this comparison is $O((1+T_N)/b)$ for consecutive blocks of length $b$ with a possibly shorter final block. For a single energy term $h_0$ at distance $r$ from the nearest cut endpoint on its own side, its backwards evolution in either system differs from the common evolution restricted to radius $r$ by at most

$$
2\|h_0\| e^{8u}(8u)^r/r!,\qquad 0\le u\le T_N.
$$

Indeed with error $e_j$ for radius $j$, Duhamel leaves at most two bonds of norm at most two, commuting with the radius-$(j-1)$ evolution. This gives $e_j(u)\le8\int_0^u(e_j+e_{j-1})(v)\,dv$, initialized by $e_0\le 2\|h_0\|$. Gronwall and iteration give the bound as in [#1474, Section 6](https://github.com/DelicateNorman/pc-90008/blob/1dd50c23faad9fac3101019175f5cf4d3acfea3c/proof.md). Use the trivial norm bound through $r\le 64(1+T_N)$ and a geometric tail beyond by $r!\ge(r/e)^r$. There are $O(1)$ terms per distance per cut. The omitted energy terms at the cuts cost at most two each. This comparison is pointwise in the selected protocol.

Take $b=\lceil\sqrt{m(1+T_N)}\rceil$ for large $N$. Then (4) and the cut cost both vanish, proving (1). A quantitative version follows directly from the order dependence in [#1474, Eq. (8)](https://github.com/DelicateNorman/pc-90008/blob/1dd50c23faad9fac3101019175f5cf4d3acfea3c/proof.md). Put $z=N/(1+T_N)\to\infty$. By Cauchy–Schwarz on the $L$ path orders, $C_L$ in (3) can be taken as $L^2[c(L+1)]^{6L+1}$ for an absolute $c$. Choosing $L=\lfloor\log z/(24\log\log z)\rfloor$ gives $C_L=z^{1/4+o(1)}$. Since $b/N=O(z^{-1/2})$, (4) and the cut comparison bound the left side of (1) by $O(\sqrt{\log\log z/\log z})$.

This entropy argument is related to the local ergotropy bounds of [Hokkyo and Ueda](https://arxiv.org/abs/2406.11112) and [the operation-time hierarchy, Corollary S6](https://arxiv.org/pdf/2608.31001#page=24). The input specific to the measured ensemble is (4).

## 3. Bringing any Gaussian state close to its passive energy

We prove a uniform construction on $B$ for every even fermionic Gaussian density matrix $\rho$ in the sense of parity invariance and Wick factorization. It applies to each positive-probability conditional state and separately to each unconditional state. Let $s=S_{\rm vN}(\rho)/m$.

**Block estimate.** Let $e_b(t)$ denote Gibbs energy per spin at entropy density $t\in[0,\log2]$ for the same open Hamiltonian on $b$ sites, using $\beta\ge0$ and endpoint limits. We use [Titov, Section 3, (4)–(5)](https://github.com/DTitovAI/physics-commons-research/blob/8f646378a3ce38574e7f5ee984b60f447be4578c/pc-90008/proof.md). The increasing convex function $e_b$ obeys

$$
|e_b(t)-e_b(t')|\le\sqrt{2D_0|t-t'|}.
$$

Indeed $de_b/dt=1/\beta$ and $\log2-t\le D_0\beta^2/2$ from the independent thermal mode variances. A product of $b$ arbitrary binary states with mean entropy $t$ per site admits passive energy per spin at most $e_b(t)+O(b^{-1/6})$ uniformly. Briefly, the information $-\log p$ of its product spectrum has variance $O(b)$ since $u(1-u)\log^2(u/(1-u))$ is bounded. Up to mass $O(b^{-1/3})$ there are at most $\exp(bt+b^{2/3})$ inputs. For Gibbs entropy $t+3b^{-1/3}$ the joint information and energy windows of radii $b^{2/3}$ have mass $1-O(b^{-1/3})$, with each weight at most $\exp(-bt-2b^{2/3})$. Map those inputs to distinct energy eigenvectors in the windows. If the target entropy exceeds $\log2$, use passive energy $\le0$. The continuity bound gives the asserted error in both cases. Compare the many-copy result of [Alicki and Fannes](https://arxiv.org/abs/1211.1209).

**Balancing the entropies.** Write $m=Rb+d$ with $0\le d<b$, $b\to\infty$, $b=o(m)$. Transform the covariance to pairs by an $SO(2m)$ rotation. Reversing one bias if needed permits determinant $+1$, and whole pairs can be reordered freely. The density matrix becomes a product in the site $X$ bases by Wick factorization. Set aside $d$ modes at the end. Sort the remaining $Rb$ modes by increasing entropy and assign successive entries cyclically to $R$ consecutive blocks, filling each block with $b$ modes. The spread between the largest and smallest block entropy sums is at most $\log 2$, since it is a sum of variations on disjoint successive rows of the sorted list. Thus every block entropy density differs from $s$ by at most $\log2\,(1/b+d/(Rb))$.

Apply the block passivations in parallel. The final energy is at most

$$
Rb\, e_b(s)+o(m)
$$

uniformly, including $O(R+d)$ for all omitted bonds and the remainder. Conversely, after **any** global unitary the sum of the $R$ block entropies is at least $ms-d\log2$ by subadditivity. The Gibbs variational principle for each marginal, convexity and monotonicity give a lower energy bound

$$
Rb\, e_b\left(\max\{0,(ms-d\log2)/(Rb)\}\right)-O(R+d)
=Rb\,e_b(s)-o(m).
$$

Consequently this construction attains unrestricted work up to $o(m)$ uniformly. It uses general gates in the block passivations.

## 4. Duration under the actual drift and amplitude constraints

1. **One layer.** Partition the spins into disjoint adjacent pairs and singletons. Cancel every intercell bond by $+ZZ$. For a cell of one or two spins let $D$ denote its entire internal drift. To implement $W$ in common time $\tau=9\pi$, choose Hermitian $L$ with $e^{-i\tau L}=e^{i\tau D} W$ and $\|L\|\le1/9$. Add $V(t)=e^{-itD}L e^{itD}$ inside this cell. The propagator is $e^{-itD}e^{-itL}$. Even if a bond control must contain only genuine two-site Pauli products, each Pauli coefficient of $V$ has magnitude at most $1/9$. Group at most nine into the single bond control and three per single-site control, omitting a scalar phase. This realizes idle identities too. Values at the two protocol endpoints can be set to zero, since jumps are allowed by piecewise continuity. No cancellation of a $1.05X$ field by a unit-norm field was assumed.

2. **Majorana rotation.** Adjacent Givens rotations in the order $a_1,b_1,a_2,b_2,\ldots$ use $X$ or $ZZ$ gates. Put $n=2m$. In row elimination, zero entry $(i,j)$, $1\le j<i\le n$, by rows $(i-1,i)$ at step $n-i+2(j-1)$. The row below in that column and both affected rows of all earlier columns have already been cleared where required. Equal-step row pairs are disjoint. Choose positive pivots, leaving last sign positive by determinant. Reverse the schedule for synthesis. At most $2n$ steps suffice, each split into at most two spin layers since neighboring $ZZ$ gates can alternate on the two bond sublattices. This costs at most $8m$ layers. For related linear-depth Gaussian circuits see [Jiang et al.](https://arxiv.org/abs/1711.05395).

3. **Block gates.** Every $b$-spin unitary up to phase takes at most some finite $f(b)$ nearest-neighbor layers independent of the unitary. For example, eliminate matrix entries by two-level rotations between computational strings. A Gray path and successive transpositions along it reduce any pair to strings differing in one bit. Each transposition is a fully conditioned single-bit flip. A fully conditioned single-bit rotation is generated by the product of its control-pattern projector and a one-bit Hermitian generator. Expanding the projector in $Z$ strings and diagonalizing the one-bit generator reduces this to commuting Pauli rotations. Each is realized by parity computation with CNOTs, one-site phases and uncomputation, using swaps to route. Diagonal residual phases have the same construction. There are $O(4^b)$ two-level rotations, $O(b)$ conditioned gates per rotation including reversal of the path, $O(2^b)$ Pauli rotations per conditioned gate, and $O(b^2)$ nearest-neighbor gates per Pauli rotation including routing. Thus $f(b)=O(8^b b^3)$ suffices. Choose $b=\lfloor \log m/(2\log 8)\rfloor$, so $f(b)\le m$ for sufficiently large $m$, padding shorter circuits with identities. The blocks run simultaneously.

In total the dimensionless duration is at most $81\pi m<21\pi N$. Both optimized work values, with and without the record, are within $O(Jm(\log m)^{-1/6})$ of their unrestricted values. Indeed the block estimate costs $O(b^{-1/6})$ per site, the continuity correction costs $O(\sqrt{1/b+b/m})$, and the discarded terms cost $O(1/b+b/m)$. Taking their difference proves (2). No monotonicity of this difference in duration was used.

## Verification

Run `python -B -I -X utf8 check.py` in this directory with Python 3.10 or newer. The [standard-library script](check.py) tests the rotation schedule, entropy balancing and fixed-order covariance truncation including singular zero-weight records. See [saved output](check_output.txt) and [research log](log.md). These are finite diagnostics. The limits follow from the estimates above.
