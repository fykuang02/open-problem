# PC-5576 · A particle-number cutoff for every quantum Coulomb minimizer

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005576/) · [Lewin, Lieb and Seiringer, p. 9](https://arxiv.org/pdf/1912.10424#page=9) · [Classical comparison, Theorem 3.9](https://arxiv.org/pdf/2201.06859#page=24)

**Theorem.** For the problem as stated, every minimizer has finite particle-number support. One cutoff works for all minimizers with the given density. No spatial moment or pointwise tail condition on the density is required.

Write $M=\int\rho$, $K=\lceil 2M\rceil$, $A=2(K+1)$ and
$$
 B=\sup_x\int\frac{\rho(y)}{|x-y|}\,dy.
$$
This is finite by $\rho\in L^1\cap L^3$ and Hölder inside the unit ball. Choose $R_0\ge1$ so $A\int_{|x|>R_0/2}\rho\le1/2$. A sufficient cutoff is the ceiling of
$$
 \max\left\{K,\ 1+48\left[R_0 AB+\frac{33\pi^2}{32R_0}+\frac K2\right]\right\}.
 \tag{1}
$$
The constants are generous. The key estimate integrates a family of spatial splittings against $dR$. Each pair with at least one distant member then saves a constant amount, whereas the kinetic localization costs are integrable. A separate constant rotation pays for the nearby pairs.

## 1. A variational comparison on two copies

Write the minimizer as a mixture of normalized fixed-number states $D_j$ with probabilities $\alpha_j$ in occupied sectors. Let $\rho_j$ be their spatial densities, $\gamma_j$ their one-particle matrices (trace $j$), $T_j$ their expected kinetic energy and $W_j$ their expected unordered Coulomb pair energy. All sector energies in use are finite. In particular Coulomb interactions on a fixed sector are form bounded with respect to kinetic energy, by the relative-coordinate Hardy inequality. The minimum itself is finite, for example by the usual finite-kinetic representability at prescribed integer mass applied to a scaled-up density and mixing with vacuum.

There is an occupied $k\le K$ with $\alpha_k\ge 1/A$ by Markov's inequality. Thus $\rho_k\le A\rho$. Fix any occupied $n>K$. For any two normalized grand-canonical states whose densities sum to $\rho_n+\rho_k$, the sum of their energies is at least the original sum. Indeed replace equal positive weights of $D_n,D_k$ in the minimizer by those states, using a weight at most $\min(\alpha_n,\alpha_k)$. The assertion includes mixtures and unnormalized components adding to total trace two.

We use the fermion space over two copies of the spin-orbital space $\mathfrak h=L^2(\mathbb R^3;\mathbb C^q)$. Under the canonical ordered identification
$$
 \mathcal F_-(\mathfrak h\oplus\mathfrak h)
 \simeq\mathcal F_-(\mathfrak h)\otimes\mathcal F_-(\mathfrak h),
$$
start in the product of two fixed-sector states. Apply the second quantization of the position-dependent real rotation with rows $(c,-s),(s,c)$, where $c=\cos\theta$, $s=\sin\theta$, acting identically on all spins. Take the two reduced states of the result. They are block diagonal in number because the joint total number is fixed. Only operators acting within one copy, summed over the two copies, enter the energy test. In particular there is **no interaction between copies**. This construction uses the enlarged space only to produce admissible competitors for the original problem.

Here are the exact changes for input states $D_n,D'$ with densities $f=\rho_n,g=\rho'$ and one-body matrices $\gamma,\gamma'$. The summed density stays $f+g$, and the kinetic increment is
$$
 \tfrac12\int |\nabla\theta|^2(f+g).
 \tag{2}
$$
Indeed there is no coherence between inputs of distinct copy label in their joint one-body matrix. The identity $|\nabla(cu)|^2+|\nabla(su)|^2=|\nabla u|^2+|\nabla\theta|^2 |u|^2$ holds for each spin-orbital. All angles used below are Lipschitz.

In each original pair law the old pair integrand $1/|x-y|$ is multiplied by
$$
 c(x)^2 c(y)^2+s(x)^2 s(y)^2=1-b(x,y),\quad
 b(x,y)=s(x)^2 c(y)^2+c(x)^2 s(y)^2 .
$$
The additional contribution is
$$
 \iint\frac{b(x,y) f(x)g(y)-2s(x)c(x)s(y)c(y)\,\mathrm{Re}\,h(x,y)}
 {|x-y|}\,dx\,dy,
 \quad h(x,y)=\operatorname{tr}_{\rm spin}(\gamma(x,y)\gamma'(y,x)).
 \tag{3}
$$
To check this, expand the normally ordered product of two creation and two annihilation fields for each output label. Terms changing an input number vanish. Two particles from one input give the displayed old-pair multipliers. For different inputs, the two direct assignments combine after the factor $1/2$ and interchange of $x,y$. The exchanged assignments carry a minus from interchanging fermion fields. Their conjugate sum and the two output labels give the second term of (3). Equivalently one may perform the expansion on antisymmetric products of the two input wave functions. These identities extend by mixtures and integration, since
$$
 |h(x,y)|\le \sqrt{f(x)f(y)g(x)g(y)}
 \le \tfrac12(f(x)g(y)+f(y)g(x))
$$
by positivity of the one-body matrices through their orbital decompositions. The densities have finite Coulomb integrals in the comparisons below.

For $D'=D_k$ take the constant angle $\pi/4$. Half of each original interaction is saved, and the added term is at most $\iint f(x)g(y)/|x-y|\,dx\,dy$. Therefore
$$
 W_n\le W_n+W_k\le 2n A B .
 \tag{4}
$$

## 2. A radius-dependent comparison

For each $R\ge R_0$ localize **only** the $k$-particle input before the rotation. On its configuration put $r_*=\max_i|y_i|$, zero for vacuum. Use a partition $\chi=\cos\eta(r_*/R)$, $\zeta=\sin\eta(r_*/R)$ where $\eta$ is zero up to $1/2$, linear to $\pi/2$ at one, and constant thereafter. This preserves antisymmetry. The unnormalized states $\chi D_k\chi$ and $\zeta D_k\zeta$ keep the original summed density and interaction. Their total kinetic cost increases by at most $\pi^2/(2R^2)$ by the partition identity and $|\nabla r_*|\le1$ almost everywhere. The first branch has trace
$$
 p\ge 1-\int_{|y|>R/2}\rho_k(y)\,dy\ge1/2 .
$$
Its normalized state $D'$ has all particles in $|y|\le R$.

Use the rotation on the pair $D_n,D'$ with weight $p$. Leave $(1-p)D_n$ and the second unnormalized branch untouched. The resulting total trace is two and total density $\rho_n+\rho_k$, so Section 1 applies with the partition cost included. Take $\theta(x)$ zero for $|x|\le2R$, linear in radius to $\pi/4$ at $3R$, and constant beyond. By (2) the rotation costs at most $\pi^2 n/(32R^2)$ before the factor $p$. There is no exchange term in (3), since $\gamma'$ is supported in the inner ball in both variables. The direct term is at most
$$
 k\int_{|x|>2R}\frac{\rho_n(x)}{|x|}\,dx
$$
because $b(x,y)=s(x)^2\le1/2$ there for $y$ in the inner ball and $|x-y|\ge |x|/2$.

For every original $n$-sector pair with $\max(|x|,|y|)\ge3R$ one has $b(x,y)=1/2$ regardless of the other particle. All other savings are nonnegative. Denote expectation over the position law of $D_n$ by $\mathbb E_n$. Dividing the variational inequality by $p$ gives
$$
 \mathbb E_n\sum_{i<j}
 \frac{\mathbf 1_{\{\max(|x_i|,|x_j|)\ge3R\}}}{2|x_i-x_j|}
 \le \frac{\pi^2}{R^2}+\frac{\pi^2 n}{32R^2}
       + k\int_{|x|>2R}\frac{\rho_n(x)}{|x|}\,dx .
 \tag{5}
$$
The angle and radial cutoff are bounded operations at each radius. No unbounded position multiplier has been applied to a state.

## 3. Integrating the comparisons

Integrate (5) over $[R_0,\infty)$ with Lebesgue measure. Tonelli applies to both nonnegative sides. The last term integrates to at most $kn/2$ since $(|x|/2-R_0)_+/|x|\le1/2$. For a pair with $r=\max(|x_i|,|x_j|)\ge6R_0$ the integrated contribution is
$$
 \frac{r/3-R_0}{2|x_i-x_j|}\ge \frac1{24}.
$$
Thus the expected count of those pairs is at most $24(\pi^2(1+n/32)/R_0+kn/2)$. All remaining pairs have separation at most $12R_0$, so their expected number is bounded by $12R_0 W_n$. Using (4) yields
$$
 \frac{n(n-1)}2\le24 R_0 nAB+
 24\left(\frac{\pi^2(1+n/32)}{R_0}+\frac{kn}{2}\right).
$$
Now $1+n/32\le33n/32$ and $k\le K$, giving (1). This holds for each occupied sector in every minimizer.

## Verification and scope

[The classical theorem](https://arxiv.org/pdf/2201.06859#page=24) concerns optimal transport without the quantum kinetic term. The comparison above uses a two-copy fermionic rotation to respect exclusion and pays the derivative costs explicitly. [The test](check.py) lifts rotations to an exterior power in a small correlated example and checks both direct and exchange terms, number reduction, the kinetic identity and the integrated pair bounds. Run `python -B -I -X utf8 check.py`. See [output](check_output.txt) and [research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
