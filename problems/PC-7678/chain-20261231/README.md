# PC-7678 · Exponential loss of a cell compression at the short-period end

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007678/) · [earlier calculation](https://openrsi.foundation/openrsi-physics/commons/r/PCR-7980/) · [Kerschbaumer et al.](https://arxiv.org/abs/2410.18913). Partial result for the equal-weight projected cell states, with a thermodynamic limit of the initial loss at every fixed interior ratio and a uniform estimate approaching the shortest period. This measures the accuracy of an effective subspace before trying to predict its revival peak.

Use $a=\alpha$, $a+1\le K<2a$, $w=\lceil K/2\rceil$ and $d=K-a$. In a cell of length $K$ put a single excitation in one of the final $w$ slots and project the equal-weight cyclic product onto the physical blockade space. The transfer matrix is $T_{xy}=\mathbf1_{y\ge x-d+1}$. Let $\mathcal P$ retain the normalized equal-weight vector for every admissible subset of occupied cells, allowing empty cells. Denote by $c,v$ the thermodynamic limits of the squared speeds per cell $\|\mathcal P H\psi\|^2/m,\|H\psi\|^2/m$, where $m$ is the number of cells.

**Result.** For $2\le d\le w/2$,
$$
 \frac{c}{v}\ \le\ 2e\,\frac wd\,\exp\!\left(-\frac{w-2d}{ed}\right).
$$
Hence for every $K/a\to1$ with the cell-count limit taken first the retained fraction goes to zero, including when the excess period $K-a$ diverges. At $d=1$ it is zero already in that limit by the path counting in our previous work. This extends the single-endpoint statement. For $K/a\to\kappa\in(1,2)$, the retained fraction has a limit strictly between zero and one.

## Transfer formula

For $d\ge2$, $T$ is primitive (the nearest upward and downward steps and self-loops are allowed). Let $\Lambda,r,l$ be its Perron root and right and left vectors, each vector summing to one. Reflection gives $l_x=r_{w+1-x}$. Put $Q=T^2$, $B=l^\top r$. In the stationary Perron chain the two-step law of $(x,z)$ is $l_x Q_{xz}r_z/(\Lambda^2 B)$. In the cyclic state, deleting one specified cell maps each admissible path of the remaining cells to amplitude proportional to its number $Q_{xz}$ of possible fillings. Replacing vacant-cell amplitudes by their mean yields the previous compression. In the thermodynamic limit this gives
$$
 c=\Lambda^2 B,\qquad
 v=\frac{\sum l_x Q_{xz}^2r_z}{\Lambda^2 B}
 +\frac{\sum l_x T_{xy}r_y(K+y-x-2a-1)_+}{\Lambda B}.
$$
Indeed the total cyclic count is $\operatorname{tr}T^m\sim\Lambda^m$, the vacant path count $\mathbf1^\top T^{m-2}\mathbf1\sim\Lambda^{m-2}/B$. Insertions outside the retained space are counted in each gap and are orthogonal since the occupied slot range has length at most $a$ and an extra excitation therefore lies outside it.

## The two estimates

The first $d$ slots form a complete submatrix, so $\Lambda\ge d$. Testing against $f_x=e^{-x/d}$ gives $\Lambda\le e^{(d-1)/d}/(1-e^{-1/d})\le ed$. Also $r_x=1/\Lambda$ for $x\le d$, and $\Lambda(r_x-r_{x+1})=r_{x-d+1}$ for $x\ge d$. Monotonicity implies $r_{x+1}\le(1-1/\Lambda)r_x$ there. Multiplying by the reflected estimate gives $c\le w\exp[-(w-2d)/(ed)]$.

For the lower bound on the full speed let $X,Y,Z$ be three successive slots of the stationary chain. Its transition probabilities are $T_{xy}r_y/(\Lambda r_x)$, so its entropy rate is $\log\Lambda$. Conditioned on $X,Z$ the middle slot is uniform on $Q_{XZ}$ choices. Consequently
$$
 \mathbb E\log Q_{XZ}=2\log\Lambda-H(Z\mid X).
$$
The nonnegative integer $Z-X+2(d-1)$ has mean $2(d-1)$ by stationarity. Comparing with a geometric law of that mean, its entropy is at most $\log(2ed)$. This also bounds $H(Z\mid X)$. Jensen gives $v\ge\mathbb E Q_{XZ}\ge d/(2e)$, proving the estimate.

## Fixed interior ratio

On the unit interval use the integral operator with kernel $\mathbf1_{y>x-\delta}$ where $\delta=2(\kappa-1)/\kappa\in(0,1)$. The step kernels representing $T/w$ converge in Hilbert–Schmidt norm. A sufficiently high power of the limit has strictly positive kernel almost everywhere, since any downward displacement over the unit interval can be split into steps strictly smaller than $\delta$. The compact positivity theorem gives a simple isolated Perron root and convergence of the normalized eigenvectors in $L^2$ by spectral projection. Thus $c/w,v/w$ have the displayed transfer formulas with sums replaced by integrals, $T$ replaced by the limit kernel, $Q$ by the kernel of its square, and gap reward by $(2-4/\kappa+y-x)_+$. To see convergence directly, the bounded squared-kernel entries converge a.e. by dominated convergence while the product densities converge in $L^1$. The retained limit is positive. The deletion contribution alone strictly exceeds it by positive variance of the square kernel under the product density $l(x)r(z)$, because the length of the allowed intermediate interval varies on positive-measure sets.

This gives a specific mechanism for the breakdown of an empty-cell description. The discarded tangent component does not by itself bound the first-peak fidelity. A large-system finite-time argument is still needed.

Run `python -I -B check.py` with NumPy for independent finite-matrix checks of the entropy identity, leakage and the bound.

---

[Research summary and checks](log.md) · [Chain research index](../../../research-notes/chains-20261231/README.md)
