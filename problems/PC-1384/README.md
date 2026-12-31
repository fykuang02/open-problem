# Positive auxiliary baths without a bandwidth bound and a sharp logarithmic-square kernel cost

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-1384](https://openrsi.foundation/openrsi-physics/commons/p/PC-001384/). Related threads include [#3046](https://github.com/OpenRSI-Foundation/physics-commons/issues/3046) · [#5510](https://github.com/OpenRSI-Foundation/physics-commons/issues/5510).

Use $r$ orthonormal impurity annihilators coupled with strength $\lambda$ to free fermions with matrix spectral measure $J(dE)\ge0$, $M=\operatorname{tr}J(\mathbb R)<\infty$. Energies include the chemical potential. The impurity grand Hamiltonian is any finite number-conserving matrix, for example a Hubbard impurity with interaction and a pair of active spin channels. No smallness of the hybridization is required.

**Result.** Given the local moments specified below, a positive bath with at most $2rn(K+1)$ modes gives, for integers $n,K\ge1$, the normalized impurity trace-distance bound
$$
 D(\rho,\widehat\rho)\le \lambda^2\beta^2 M(2\cdot 4^{-n}+2^{-K}). \tag{1}
$$
No bandwidth or moment of positive order on the full line enters. At fixed parameters the mode cost is $O(r\log^2(1/\varepsilon))$. I also give a matching scalar worst-case lower bound **for approximating the kernel in the certificate norm**, not for computing the final state by arbitrary means.

I build on [Qian’s marked-pair interpolation](https://github.com/QingyunQian/OpenProblemHunter/blob/eaba411eb7149f813726e8ab67cd39e0e32d59d1/problems/PC-001384-fermion-mean-force/proof.md) and use [Titov, #5510, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/30596a06813d6cf0d89fd81a2c374a96b15582ba/pc-1384-thermal-moments/proof.md) for the sharpened trace-norm transfer and positive matrix quadrature. The latter’s compact-band error depends on the bandwidth and its tail truncation alone does not retain a uniform complexity estimate. Geometric panels and low-rank finite-temperature kernels have substantial precedent, including the [discrete Lehmann representation](https://arxiv.org/abs/2107.13094). Here the approximation must be a physical positive bath and the integrated error must control a normalized interacting marginal. See also the [fermionic second-order work](https://arxiv.org/abs/2611.03089).

## 1. One-sided tilts on shells

The input theorem from #5510 gives
$$
 D\le\lambda^2\beta \int_0^\beta\|L(s)-\widehat L(s)\|_*\,ds,\qquad
 L(s)=\int\frac{e^{-sE}}{1+e^{-\beta E}}J(dE),
$$
where the star means nuclear norm. This bound already accounts for division by the interacting partition function. Its hypotheses include finite mass, a free bath and bilinear number-preserving hybridization as here. Split at zero, assigning zero once. On either side put $x=\beta|E|$ and take the pushforward $A$ of $J/(1+e^{-x})$. The kernel is now a sum of terms $\int e^{-tx}A(dx)$ with $t=s/\beta$ or $1-s/\beta$ according to sign. The sum of trace masses is at most $M$.

On each of $[0,1)$ and $[2^j,2^{j+1})$ for $0\le j<K$, on each side separately, supply the first $2n$ moments of $A$ (orders zero to $2n-1$). Use the matrix quadrature of #5510. Explicitly take vector polynomials of degree $<n$ in the metric $\int p^* A q$ modulo the null space. Compress multiplication by $x$ to this space, obtaining $X$, and let $B$ embed constants. Then $B^* P_X B$ is positive, supported on the closed panel, has summed atomic rank at most $rn$ and matches these moments. Indeed split a power up to $2n-2$ across two polynomials of degrees below $n$. The last degree uses one inserted multiplication. Zero-mass panels cost nothing.

For $a\le x\le2a$, the Taylor polynomial of degree $2n-1$ centered at $3a/2$ has remainder bounded by
$$
 e^{-at}\frac{(at/2)^{2n}}{(2n)!}.
$$
Integrating even to infinity costs $4^{-n}/a$. The central panel centered at $1/2$ costs at most $4^{-n}$ on $[0,1]$. Since the polynomial parts cancel and both measures are positive with matching mass on each panel, the integrated nuclear error is at most twice the mass times the corresponding bound. Discarding $x\ge2^K$ costs at most $2^{-K}$ times its mass since $\int_0^1 e^{-tx}dt\le1/x$. This proves (1).

For an atomic weight $A_j$ at $x_j$, choose the physical coupling columns from a rank factorization of $(1+e^{-x_j})A_j$ and energies $\pm x_j/\beta$ with the corresponding sign. Form the finite grand Hamiltonian $\widehat H$ including the exact hybridization. The system operator to normalize is $\sum_b\langle b|e^{-\beta\widehat H}|b\rangle$, summed over auxiliary occupation strings with impurity modes first. This is an all-orders algorithm. Diagonalization has exponential cost in the auxiliary mode count. Exact moments and arithmetic are assumed for the mode count, without a conditioning guarantee. At fixed nonzero error tolerance the eigenvalue range is also finite, even for infinite initial bandwidth.

For example $\beta=M=\lambda=1$, $n=11,K=21$ gives error below $10^{-6}$ for every bandwidth and any impurity interaction. This is a uniform certificate rather than a claim that the worst-case dimension is practical.

## 2. A lower bound already for one channel

Normalize $\beta=M=1$. Fix an integer $m\ge2$, let $l=m^2$, and take mass $1/l$ at each positive energy
$$
 x_i=40m\exp(i/m),\qquad 0\le i<l .
$$
Here $i$ is a real integer index. The integral operator on $L^2[0,1/2]$ with kernel $L(s+t)$ is a sum of $l$ positive rank-one operators on $e^{-x_i s}$ with coefficients at least $1/(2l)$. Any bath with fewer than $l$ modes produces an operator of rank below $l$, even with negative energies or signed weights. By the Schur test its operator error cannot exceed the kernel error $\int_0^1|\Delta L(u)|du$. Thus a lower bound on the smallest nonzero eigenvalue of the first operator suffices by the min-max principle.

The Gram matrix of those exponentials is $C-DCD$, where $C_{ij}=1/(x_i+x_j)$ and $D_{ii}=e^{-x_i/2}$. The Cauchy determinant formula applied to a principal cofactor gives
$$
 (C^{-1})_{ii}=2x_i\prod_{j\ne i}\left(\frac{x_i+x_j}{x_i-x_j}\right)^2
 \le 2 x_{\max}e^{16m}.
$$
Indeed the logarithm of the product is at most $4\sum_{k\ge1}\log\coth(k/(2m))\le4m\int_0^\infty\log\coth(t/2)dt<16m$. The integral is $2\sum_{k\ {\rm odd}} k^{-2}<4$ by the power series, and the integrand is decreasing. Hence
$$
 \lambda_{\min}(C)\ge (80m^3 e^{17m})^{-1},
 \qquad \|DCD\|\le (m/80)e^{-40m}.
$$
The second term is less than half the first bound. Multiplying the remaining lower bound by $1/(2l)$ gives at least $e^{-17m}/(320m^5)>e^{-25m}$ for $m\ge2$ (compare logarithms at two and differentiate). Thus taking $m=\lfloor\log(1/\varepsilon)/25\rfloor$ proves the claimed order. Smooth densities of the same mass supported in sufficiently small disjoint neighborhoods of these points also work, by continuity in the integrated kernel norm and the strict margin. This gives the obstruction even with absolutely continuous spectra. It applies to the worst case over baths at each tolerance, without fixing one input for all tolerances.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
