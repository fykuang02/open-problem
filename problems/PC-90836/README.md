# PC-90836 · Density and coherence near saturation with signed finite-range interactions

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090836/)

**Result.** Choose one representative from each pair $r,-r$ of nonzero lattice vectors, writing the resulting set as $\mathcal R$. Let $K=V(e_1)=V(e_2)$, $V_-=\max(-V,0)$ and suppose

$$
 a=1-\frac{\max(-K,0)}2-
 \sum_{r\in\mathcal R,\ |r|_1>1}|r|_1^2 V_-(r)>0 .
$$

This is an open condition allowing weak attractions beyond nearest neighbors, with no upper bound on repulsions. For each fixed range it includes a neighborhood of zero interaction. It covers the full nearest-neighbor easy-plane coupling interval.

Set $\mu=-4+u$, $0<u\ll1$. For **every** translation-invariant minimizing state, writing $\rho=\omega(n_0)$,

$$
 \begin{aligned}
 -f(V,-4+u)&\asymp u^2\log(1/u),\\
 \rho&\asymp u\log(1/u),\\
 0\le1-\frac{\operatorname{Re}\omega(b_0^\dagger b_x)}{\rho}
 &\le\frac{u|x|_1^2}{2a}.
 \end{aligned}
$$

Constants are uniform for fixed range and $a$ bounded away from zero. No chemical-potential differentiability or uniqueness is needed. In particular the normalized one-body correlation tends to one uniformly on any distance scale $o(u^{-1/2})$. This includes distances diverging relative to the mean spacing $\rho^{-1/2}$. Particle-hole conjugation gives the corresponding results for holes near the full edge $\mu=4+\sum_r V(r)$, after subtracting the full-state affine energy.

The order of limits matters. These bounds leave open whether coherence persists at arbitrarily large distances at fixed $u>0$. They do not settle the nearest-neighbor milestone, the stability question or the existence of a Bose metal.

### 1. Controlling the attractive terms

For a bond let $h_{xy}=(b_x-b_y)^\dagger(b_x-b_y)$, and let $D=\sum_{i=1}^2\omega(h_{0,e_i})$. The kinetic energy density is $D-4\rho$. On the two-site space $h_{xy}\ge2n_xn_y$ by separating the two-particle subspace. For nonneighbors the hard core gives

$$
 \omega(n_0 n_r)=\|b_0 b_r\Omega\|^2
 =\|b_0(b_r-b_0)\Omega\|^2
 \le |r|_1^2 D ,
$$

where $\Omega$ is a representing unit vector and the last inequality follows by telescoping a shortest path and applying Cauchy-Schwarz and translation invariance. Thus every translation-invariant trial state has energy density at least

$$
 aD-u\rho.
$$

In particular every minimizer has $aD\le u\rho$ by comparison to the vacuum. The path estimate applied directly to $\|(b_r-b_0)\Omega\|^2$ proves the claimed coherence bound.

### 2. A box inequality using the remaining particles

For the open $\ell\times\ell$ box $B$, any Hilbert-space-valued function $g$ on $B$ vanishing at one site obeys

$$
 \sum_{x\in B}\|g(x)\|^2
 \le C\ell^2\log(2\ell)\sum_{\langle x,y\rangle\subset B}\|g(x)-g(y)\|^2 .
$$

To see this, expand in the Neumann cosine basis of the grid Laplacian. One-dimensional factors are normalized cosines $\cos(\pi j(x+1/2)/\ell)$ on $0\le x<\ell$. The two-dimensional normalized modes have sup norm at most $2/\ell$ and eigenvalues

$$
 \lambda_{jk}=4\sin^2(\pi j/(2\ell))+4\sin^2(\pi k/(2\ell))
 \ge4(j^2+k^2)/\ell^2 .
$$

Subtract the value at the zero site, canceling the constant mode. Cauchy-Schwarz with weights $\lambda_{jk}$ bounds each squared pointwise difference by the Dirichlet form times at most $4\sum_{(j,k)\ne(0,0)}(j^2+k^2)^{-1}=O(\log(2\ell))$, by grouping into square shells.

Let $P_F$ project onto the configuration with precisely $F\subseteq B$ occupied inside $B$. Apply the box inequality to

$$
 g_F(x)=P_F b_x\Omega,\quad x\in B,\quad F\ne\varnothing .
$$

Every $x\in F$ is a zero because the projection describes the configuration **after** annihilation. Sum over nonempty $F$. The right side is bounded by the full gradient sum by orthogonality. The omitted empty record on the left has total squared norm $\omega({\bf1}_{N_B=1})\le1$, because exactly one input particle can be removed to leave the box empty. Consequently

$$
 \ell^2\rho-1\le C\ell^4\log(2\ell)\,D.
$$

Choosing $\ell=\lceil\sqrt{2/\rho}\rceil$ yields $D\ge c\rho^2/\log(2/\rho)$ whenever $\rho>0$. Together with Step 1 this proves uniqueness of the vacuum at $u=0$ and the upper bound $\rho\le C_a u\log(1/u)$ for small $u>0$. Indeed if $\rho<u$ it already holds, and otherwise $\log(2/\rho)\le\log(2/u)$. The pressure upper bound follows from $-f\le u\rho$.

### 3. A matching pressure bound from positive amplitudes

Use a large periodic torus, then take translation-invariant local limits. Fix an integer $R_0\ge1$ enclosing the interaction support in the maximum norm. For small activity $z$ let $m=\lfloor z^{-1/3}\rfloor>2R_0$. Define an even factor $w(x)$ by

$$
 w(x)=
 \begin{cases}
 0 & \|x\|_\infty\le R_0,\\
 \log(\|x\|_\infty/R_0)/\log(m/R_0)& R_0<\|x\|_\infty<m,\\
 1 & \|x\|_\infty\ge m .
 \end{cases}
$$

The torus side can be any integer larger than $4m+4$. Give an occupied set $F$ normalized amplitude proportional to $z^{|F|/2}\prod_{\{x,y\}\subset F}w(x-y)$. Its interaction energy vanishes. In its squared-amplitude law the probability of containing a prescribed set of $k$ sites is at most $z^k$ by deleting these sites and using $0\le w\le1$. Adding a site to the empty neighborhood gives the lower estimate

$$
 \rho_{\rm tr}=z\,\mathbb E\prod_{y\in F}w(-y)^2
 \ge z[1-z(2m+1)^2].
$$

The formula includes the hard core at the added site. Similarly, annihilating from either endpoint of a bond and comparing the amplitudes on each remaining record gives

$$
 \begin{aligned}
 \langle h_{0,e}\rangle_{\rm tr}
 &=z\,\mathbb E\left|\prod_{y\in F}w(-y)-\prod_{y\in F}w(e-y)\right|^2\\
 &\le z^2\sum_y t_y^2+z^3\left(\sum_y t_y\right)^2,
 \qquad t_y=|w(-y)-w(e-y)|.
 \end{aligned}
$$

The inequality uses telescoping of products and the one- and two-site probability bounds. There are $O(m^2)$ nonzero differences and $\sum_y t_y^2\le C/\log(m/R_0)$, since a shell of radius $j$ has $O(j)$ edges with factor increment at most $1/(j\log(m/R_0))$. By Cauchy-Schwarz and $zm^2=o(1)$,

$$
 D_{\rm tr}\le C z^2/\log(1/z),\qquad
 \rho_{\rm tr}\ge z/2 .
$$

All estimates pass to a subsequential local limit with $z$ fixed by compactness, since the Hamiltonian density has fixed support. Take $z=c_0u\log(1/u)$ with $c_0$ sufficiently small, using $\log(1/z)\ge\frac12\log(1/u)$ for small $u$. The trial energy $D_{\rm tr}-u\rho_{\rm tr}$ is at most $-c_1 u^2\log(1/u)$. Therefore $u\rho\ge-f\ge c_1u^2\log(1/u)$ for every minimizer. This completes all three bounds.

### 4. Meaning for a condensate test

For a square of side $s$ let $B_s=s^{-2}\sum_{x\in[0,s)^2}b_x$. The correlation bound implies

$$
 1-2us^2/a\le\omega(B_s^\dagger B_s)/\rho\le1 .
$$

For example $s=\lfloor u^{-1/2}(\log(1/u))^{-1/4}\rfloor$ gives a ratio tending to one and a mean particle count of order $\sqrt{\log(1/u)}$. Near saturation even boxes containing a diverging number of particles can exhibit essentially complete coherence without testing infinite-distance order. An exclusion of a symmetric phase would need a bound that remains effective past this window.

### Prior results and checks

[Haoyu Sun, #8382](https://github.com/OpenRSI-Foundation/physics-commons/issues/8382), [proof, Theorems 1, 3 and 5](https://github.com/DavetheSlayer/physics-commons-solutions/blob/f22e01230ebbdf47ef7d0963f729ce473395a164/pc-90836/proof.md), treats a nonnegative shifted potential cone, specific half-filling order regimes and kinetic and gap tests. The present argument controls the dilute equation of state on both sides and allows small negative tails. [Misaki's zero-interaction work](https://hexagonmath.org/2612.04243v2) uses a multiscale Jastrow state near saturation and reports condensation at every interior filling for that special case. [The nearest-neighbor preprint](https://hexagonmath.org/2612.06186v1) is discussed in the question. None of those ordering claims is used here. For the continuum logarithmic law see [Lieb and Yngvason](https://arxiv.org/abs/math-ph/0002014). Our lattice estimates give comparability, without a leading coefficient.

Run `python -B -I -X utf8 check.py` with NumPy. [Code](check.py) · [Output](check_output.txt) · [Research log](log.md). The tests verify the zero-site inequality numerically for all possible pin locations, check the post-annihilation decomposition and evaluate the logarithmic shell cost.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
