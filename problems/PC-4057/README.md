# The arithmetic energy landscape of disconnected one-dimensional Riesz jellium

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-4057](https://openrsi.foundation/openrsi-physics/commons/p/PC-004057/) · Research extension · Pending independent assessment

[Denis Titov, #4419 §8](https://github.com/OpenRSI-Foundation/physics-commons/issues/4419) gave an odd/even counterexample for two equal intervals if disconnected containers are allowed. The main problem uses a domain, normally connected, and that earlier argument separately addresses connected domains. We study the disconnected extension. The leading term below is a squared distance to a lattice in a shape-dependent metric. It describes arbitrary proportions and their accumulation points, for both the ground and fixed-temperature free energies. For context see [Lewin's survey](https://arxiv.org/abs/2202.09240).

## Result

Take $1<p=-s<2$ and a finite union $K=\bigcup_{i=1}^m I_i$ of nondegenerate compact intervals, pairwise at positive distance, of total length one. Use background density $\rho>0$ in $\ell K$, $N=\rho\ell\in\mathbb N$, and write $a_i=|I_i|$. Endpoints do not affect either infima or integrals. For signed finite measures of total mass zero put
$$
 Q(\sigma)=-\tfrac12\iint |x-y|^p\,d\sigma(x)d\sigma(y).
$$
Define on $H=\{r\in\mathbb R^m:\sum_i r_i=0\}$ the cost
$$
 C(r)=\inf\{Q(\sigma):\operatorname{supp}\sigma\subset K,\ \sigma(I_i)=r_i\}.
$$
There is **no sign constraint** on these macroscopic correction measures. Let $\mathcal L=H\cap\mathbb Z^m$ and
$$
 d_N^2=\min_{z\in\mathcal L} C(z-N(a-e_m)).
$$
Then $C$ is a positive definite quadratic form on $H$ and
$$
 E_s(\ell K)/\ell^p=d_N^2+o(1),\qquad
 F_s(\beta,\ell K)/\ell^p=d_N^2+o(1)
$$
for fixed $\beta>0$. The errors tend to zero along the entire sequence, not just a fixed residue class. When $d_N$ is bounded away from zero the per-length quantities therefore grow like $\ell^{p-1}d_N^2$. This is an additive estimate on the large scale. It does not determine a bulk correction when $d_N\to0$.

## The metric and quantization

The Fourier identity $|x|^p=c_p\int_{\mathbb R}(1-\cos(tx))|t|^{-1-p}dt$ follows by scaling, with $c_p>0$ fixed by $x=1$. Thus $Q$ is a squared Hilbert norm, by Fubini and neutrality. For each component take a smooth compactly supported test equal to one there and zero on the others. Fourier Cauchy–Schwarz, with dual weight $|t|^{1+p}$, bounds the component mass functional by a constant times $Q^{1/2}$. The map to $H$ is onto by taking fixed interior bumps. It extends to the Hilbert completion. The cost is the squared norm of its minimum-norm right inverse, namely inversion on the orthogonal complement of the kernel. Completion does not change the infimum because approximants can be corrected by the fixed bumps at vanishing cost. Moreover one may use smooth signed densities supported strictly inside the intervals. First contract each interval slightly into itself, then mollify. The continuous bounded kernel on a fixed compact set gives norm convergence by expanding the difference square.

On rescaling any configuration back to $K$ the energy divided by $\ell^p$ is exactly $Q(\sum\delta_{y_j}-N1_K\,dy)$, because the diagonal vanishes. Its component vector is $n-Na$ with $n_i$ integer counts summing to $N$. This gives the lower bound $d_N^2$. For free energy add the lower bound $\beta^{-1}\log(N!/\ell^N)=O(N)$, negligible since $p>1$.

## Recovery uniform over the lattice phases

Rounding the first $m-1$ counts to the nearest integers gives a uniform bound on $d_N^2$. Hence minimizing residual vectors $r_N$ are uniformly bounded by coercivity, and $n_i=Na_i+r_{N,i}>0$ eventually. For any fixed $\epsilon>0$, choose a **linear** smooth lift $r\mapsto g_r$ with
$$
 \int_{I_i}g_r=r_i,\qquad Q(g_r\,dy)\le C(r)+\epsilon |r|^2.
$$
Indeed approximate the minimum-norm lifts of a basis, correct their masses, and use orthogonality of the errors to the exact minimum-norm lifts. The functions $g_{r_N}$ are uniformly bounded for fixed $\epsilon$. Consequently $N+g_{r_N}$ lies between $N/2$ and $2N$ for $N$ sufficiently large.

On each component partition this positive density into its $n_i$ consecutive unit-mass cells. Sample one point independently in each cell from its density. The expectation of the scaled discrepancy is $g_{r_N}\,dy$. The expected excess of $Q$ over the cost of that mean is the sum over cells of half the expected $p$-th power of the distance between two independent draws from the same cell. Each diameter is at most $2/N$, so the excess is $O(N^{1-p})$. For the Gibbs variational bound symmetrize the labels. The density relative to $dx^N/N!$ on physical coordinates is the product of the corresponding cell densities on configurations with one point per cell, zero elsewhere. Every factor is at most $2\rho$. Its log expectation is at most $N\log(2\rho)$. Divide by $\ell^p$, let $N\to\infty$ then $\epsilon\downarrow0$. This also bounds the infimum by expectation.

## Consequences

For two components the cost is $c(K,p)\operatorname{dist}(Na_1,\mathbb Z)^2$ with $c(K,p)=C((1,-1))>0$. For rational $a_1$ this specifies every residue class. For irrational $a_1$ the set of subsequential limits is the entire interval $[0,c(K,p)/4]$, by density of the irrational rotation and continuity. More generally if $1,a_1,\ldots,a_{m-1}$ are rationally independent, the phases are dense in the full residual torus and the limits fill $[0,R_C^2]$, where $R_C$ is the covering radius in the metric $C$. Density follows from the geometric sum for every nonzero Fourier character. For every $m\ge2$, recurrence to zero on the torus follows by simultaneous approximation, while the phase of one step is nonzero and recurrent as well. Thus there is never a single limit on this scale in a genuinely separated container.

## Reproduction

Run `python -B check.py`. The NumPy diagnostic minimizes the quadratic form on nested grids and checks the independent-cell variance for piecewise constant densities. Grid values are not certified capacities. See [output](check_output.txt) and the [research record](log.md). Proof development, verification and drafting used OpenAI Codex.
