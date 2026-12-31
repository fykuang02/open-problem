# PC-1199 · An all-time lower bound using translation sectors

**Lean supplement.** See the [proved components and remaining hypotheses](../../research-notes/chains-20261231/lean/README.md) and [comparison with the full question](../../research-notes/chains-20261231/lean/SCOPE.md). The full task remains open here.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Analytical research note. No Lean verification is claimed.

Partial result for [PC-1199](https://openrsi.foundation/openrsi-physics/commons/p/PC-001199/). We use the compression strategy behind the [small-time estimates, #1072](https://openrsi.foundation/openrsi-physics/commons/r/PCR-1072/) and the peripheral algebra in [Bertini, Kos and Prosen](https://arxiv.org/abs/1805.00931) and [our PC-1198 calculation](https://openrsi.foundation/openrsi-physics/commons/r/PCR-6764/). The result is explicit at every time and uniform in the field mean and signs. Its size dependence is poor, so the conjectured positive infimum remains open.

Write $C_t=\binom{2t}{t}/(t+1)$, $D_t=\operatorname{lcm}(1,\dots,t+1)$ and
$$ B_t=\min\{C_t,\lfloor C_t/t+2\,2^{3t/2}+t2^t\rfloor\}. $$
Then for $t\ge1$,
$$ \Delta(t;\sigma,\bar h)\ge
 \frac{1-e^{-4\sigma^2}}{320}\,(2D_t)^{-B_t}. $$
For a wholly integer bound replace the floor by a ceiling. Thus the exponent in the suppression is $O(C_t)$ using $\log D_t=O(t)$, rather than $O(t C_t)$ from applying the determinant step on the full singlet space. No count of exact peripheral states is necessary.

### Reduction to a Hermitian compression

Use cyclic ordering to write the transfer on Hilbert–Schmidt vectors as $\mathcal U O_\sigma$ with $\mathcal U=\operatorname{Ad}(RW e^{-i\bar h M_z})$, $R=e^{\pm i\pi M_x/4}$ and $W$ diagonal with entry $(-1)^{\#\mathrm{walls}/2}$. A scalar phase in $W$ drops out. Either Ising sign gives the same adjoint. Let $P_a$ project onto operators commuting with $M_a$, $P$ onto collective singlets, and $H=\operatorname{Ad} W$. Then $H^2=I$. The collective rotation $R$ acts after $W$ and need not act trivially on $W X W$. The equality used below is **after undoing $R$**.
$$ \operatorname{Ad}(R^{-1})\,\mathcal U O_\sigma P=HP,
\qquad \operatorname{Ad}(R^{-1})P=P. $$
Thus the compression is $PHP$.

Let $X$ be a unit eigenvector for $|\lambda|<1$ and $r^2=(1-|\lambda|^2)/(1-e^{-4\sigma^2})$. Then $\|(1-P_z)X\|\le r$ by dephasing. Since $\mathcal U$ maps the zero $z$-weight space to the zero $y$-weight space, $\|(1-P_y)X\|\le r/|\lambda|$. For $|\lambda|\ge1/2$,
$$ d^2=\|(1-P)X\|^2\le10r^2. $$
Indeed $(1-P_y)+(1-P_z)\ge(1-P)/2$. On each integer-spin $\ell>0$ irrep of collective rotations the two weight-zero lines have overlap in magnitude $|P_\ell(0)|\le1/2$ by the zonal spherical harmonic addition formula and the central binomial expression for the Legendre polynomial. Copies are orthogonal.

The eigenvectors of $PHP$ at $\pm1$ on the singlet space are exact $H$ eigenvectors by norm equality and hence peripheral transfer eigenvectors. A contraction's unimodular eigenvectors are reducing, so $Y=PX$ is orthogonal to all of them. Define $\gamma$ as the minimal distance of the remaining compression spectrum to either endpoint, using one if none remains. By the undone rotation identity $\|(H-\lambda)Y\|\le2d$. Choose the sign $\epsilon$ nearest $\lambda$. The opposite $H$ eigenspace has component at most $2d$ in $Y$ since $|-\epsilon-\lambda|\ge1$. Thus
$$
 \gamma\|Y\|^2\le\langle Y,(I-\epsilon H)Y\rangle\le8d^2 .
$$
If $d^2\le1/2$, this gives $\gamma\le160 r^2$. If $d^2>1/2$ use $\gamma\le1$ and $d^2\le10r^2$. The case $|\lambda|<1/2$ already satisfies the asserted inequality. This also gives the sharper general lower bound $(1-e^{-4\sigma^2})\gamma/320$.

### Arithmetic estimate with two independent translations

Vectorize and identify each dual qubit with a fundamental qubit by the real antisymmetric unit matrix. This gives $2t$ spin halves, so $\operatorname{rank}P=C_t$ by subtracting the weight-one multiplicity from weight zero. The singlet projection is the Haar average of tensor powers. It has only balanced rows and columns. If two balanced strings differ on $2k$ positions the entry is $(-1)^k/[(t+1)\binom tk]$ by integrating $u^{t-k}(1-u)^k$ over uniform $u\in[0,1]$ (squared first entry of a Haar spinor). These denominators divide $D_t$ since $(t+1)\binom tk=(t+1)!/[k!(t-k)!]$ and in each prime valuation every power up to $t+1$ contributes at most one by the floor formula.

The compression maps the lattice of integral singlet vectors to $D_t^{-1}$ times itself. This lattice spans the singlet space by rationality of $P$. Therefore $D_t PHP$ has algebraic-integer eigenvalues there. Independent cyclic translations in the two copies commute with $P,H$. A simultaneous character block has dimension at most
$$
 C_t/t^2+2\,2^{3t/2}/t+2^t.
$$
Indeed, in the character average the identity contributes $C_t/t^2$. For a nonidentity translation on one copy, the trace after restriction to singlets is a Haar integral of a product of spinor traces along permutation cycles, bounded by two per cycle. The moved copy has at most $t/2$ cycles. There are $2(t-1)$ elements moving just one copy, and the terms moving both have at most $t$ cycles in total.

Group each block with its Galois conjugates. The grouped projection is rational, has rank at most $B_t$. For a nontrivial pair of translation characters, its orbit has at most $\varphi(t)\le t$ elements, which gives the stated rank bound. The trivial pair has orbit size one. For either sign the product of the nonzero eigenvalues of $D_t(I\pm PHP)$ on this grouped singlet space is a nonzero integer, as the characteristic polynomial has rational algebraic-integer coefficients. Every factor is at most $2D_t$. Thus each nonzero unscaled gap is at least $(2D_t)^{-B_t}$. The bound remains small even at modest time and does not supersede the numerical constants of #1072 where available.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
