# PC-5299 · When hidden energy variation preserves a whole barrier-model MSD

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005299/) · [2019 preprint](https://arxiv.org/abs/1905.11514) · [Ternary-liquid study](https://arxiv.org/abs/2603.09027) · [Hopping and frequency-dependent diffusion](https://jcdyre.dk/2002_PCCP_4_3173.pdf) · [General Markov coarse-graining background](https://epubs.siam.org/doi/abs/10.1137/22M1473996?journalCode=sjmaah)

**Partial, conditional mechanism.** In an equilibrium network of inherent states I prove an error bound for the entire time-dependent mean squared displacement (MSD). The bound is uniform in the range of coarse barrier heights, the number of states and the observation time. Arbitrarily broad minimum energies within a basin are allowed. What matters here is the total statistical weight per basin and whether equilibration within it beats escape. Even with exactly equal total weights, a hidden minimum can introduce an extra relaxation pole that no rescaling of the two axes removes.

## Model and bound

Use a finite connected reversible jump network, allowing parallel edges and unwrapped increments, as on a periodic lattice. State $i$ has positive equilibrium mass $w_i$, proportional for example to its vibrational weight times $e^{-\beta E_i}$. The jump rate along an edge to $j$ is $c_e/w_i$ with symmetric conductance $c_e>0$. Orient each edge once and attach a signed increment $d_e$, changing sign for reverse jumps. Start at equilibrium. Let $M(t)$ be the second moment of the accumulated increment. Scalar results sum over vector components.

Group states into $n$ basins and normalize masses and conductances by the same factor so $\sum_i w_i=n$. Suppose

1. Each basin has mass in $[1-\delta,1+\delta]$, with $0\le\delta<1$.
2. Internal edges have zero increment. External edges carry the corresponding coarse displacement. Each site's total external rate is at most $B$.
3. On each basin the reflecting internal chain has gap at least $\gamma>0$, meaning $\sum_{\rm int}c_e|h_j-h_i|^2\ge\gamma\sum_i w_i|h_i|^2$ there for every function with zero basin mean. Singletons impose no constraint.

Collapse each basin to a point of mass one, retaining external conductances and displacements. Combine equivalent parallel edges by adding conductances. If the coarse geometry and conductances are those of a cubic random barrier model (RBM), its equilibrium MSD $M_0$ includes the barrier-induced subdiffusive crossover. For any coarse geometry,
$$
 |M(t)-M_0(t)|\le
 \left[48(1+\delta)B/\gamma+
 12\delta\sqrt{(1+\delta)/(1-\delta)}\right]M_0(t)\qquad(t>0).
$$
The constants are conservative. Also, if the actual increments include a state gradient $r_j-r_i$, the accumulated difference telescopes. Its effect on the square root of the MSD is bounded by $2(\sum_i w_i|r_i-\bar r|^2/n)^{1/2}$, with $\bar r$ the equilibrium mean. This term matters at short times.

## Frequency identity

Use the incidence operator $(Af)_e=f_j-f_i$, and write $C=\operatorname{diag}(c_e)$, $W=\operatorname{diag}(w_i)$, $L=A^T C A$, $b=-A^T C d$. Let $D(z)$ denote $z^2/2$ times the Laplace transform of $M(t)$. Then
$$
 nD(z)=d^T C d-b^T(L+zW)^{-1}b.
$$
Indeed the mean displacement function from each starting state solves $W\dot h=b-Lh$, $h(0)=0$, by first-step conditioning. The equation for the second moment, averaged against $w_i/n$, gives $nM'(t)=2d^TCd-2b^Th(t)$ by pairing reversed edges. This proves the identity initially for $\Re z>0$. It also shows that $nD$ is the stationary value in $f$ of
$$
 (d+Af)^T C(d+Af)+z f^T W f,\qquad f=(L+zW)^{-1}b.
$$
Use bilinear transposes at complex $z$. For real $z>0$ this is a minimum.

In the ordinary Euclidean coordinates $W^{1/2} f$, diagonalize $W^{-1/2}LW^{-1/2}$. The constant mode has zero overlap with $W^{-1/2}b$. Thus
$$
 D(z)=D(0)+\sum_{\lambda>0}a_\lambda\,z/(z+\lambda),
\quad a_\lambda\ge0,\quad D(0)\ge0,
$$
where $n a_\lambda$ is the squared projection of $W^{-1/2}b$ onto the mode divided by $\lambda$. The residual after minimizing the edge norm at zero frequency has squared norm $nD(0)$. Orthogonality of this residual to gradients then gives
$$
 \|d+Af(z)\|_C^2+|z|\|f(z)\|_W^2
 = nD(0)+n\sum_\lambda a_\lambda
 \frac{|z|^2+|z|\lambda}{|z+\lambda|^2}\le 4nD(|z|)
$$
for $|\arg z|\le 2\pi/3$ since $|z+\lambda|\ge(|z|+\lambda)/2$. These norms use complex conjugation.

## Two comparison steps

First constrain $f$ to be constant on each basin, keeping the **actual** basin masses. Call the resulting functions $f_c,D_c$ and lift $f_c$ to the full network. Let $P$ be orthogonal projection onto basin constants in the mass inner product. The residual $r=b-(L+zW)f_c$ annihilates those constants. For any vector $h$,
$$
 |h^*r|\le \sqrt{2B}\,\|(I-P)h\|_W \|d+Af_c\|_C.
$$
In fact the mass term drops against $(I-P)h$, the internal edge residual vanishes and the exterior edge norm of $A(I-P)h$ is bounded by the external rates. Set $h=(L+zW)^{-1}r$. Sector coercivity gives
$$
 |h^*r|\ge \tfrac12(h^*Lh+|z|h^*Wh)
 \ge \tfrac12\gamma\|(I-P)h\|_W^2 .
$$
By completing the square $n(D_c-D)=r^Th$. Applying the residual estimate also with the conjugate test vector, then the preceding spectral bound to the coarse network, yields
$$
 |D_c(z)-D(z)|\le 16(B/\gamma)D_c(|z|).
$$

Second write $W_c$ for the diagonal matrix of actual basin masses on the coarse graph. The equal-mass comparison uses $I$ in its place and the same $b_c,L_c$. The resolvent identity gives $n(D_c-D_0)=z f_c^T(W_c-I) f_0$ in coarse coordinates. At positive argument $x$ the minimum principle gives $D_c(x)\le(1+\delta)D_0(x)$. Hence the same spectral norm bound on the two coarse networks gives
$$
 |D_c(z)-D_0(z)|\le 4\delta\sqrt{(1+\delta)/(1-\delta)}D_0(|z|).
$$

## Transfer to physical time

Let $H$ be the sum of the two error coefficients after replacing $D_c(|z|)$ by $(1+\delta)D_0(|z|)$. Invert $(D-D_0)/z^2$, the transform of $(M-M_0)/2$, on the rays of arguments $\pm2\pi/3$ outside radius $1/t$, joined by the arc through $1/t$. This is ordinary inverse Laplace deformation for rational functions with poles on the nonpositive real axis and quadratic decay at infinity. On the rays $D_0(|z|)\le |z|tD_0(1/t)$ by the positive spectral representation. The arc contributes at most $(2e/3) H t D_0(1/t)$ and the two rays contribute at most
$$
 \frac{H t D_0(1/t)}{\pi}\int_1^\infty e^{-u/2}\frac{du}{u}.
$$
Their sum is below $3H tD_0(1/t)$. The spectral expansion yields $M_0(t)/(2t)\ge D_0(1/t)$ since $(1-e^{-x})/x\ge1/(1+x)$. This proves the stated time-domain bound.

## A finite-rate failure and a test for liquids

Take two alternating types of site on an unwrapped chain. From the first type to the second use increments $+1,-1$ with conductances 2 and 1. The equal-mass coarse curve has $D_0(z)=3/2-1/(z+6)$. Split the first site into two hidden states of masses $1/2,1/2$, joined with positive finite conductance $g$. Attach both external edges only to the first hidden state. Now $W^{-1}b=(2,0,-1)^T$. Its image under $W^{-1}L$ has second component $-4g$, so it is no eigenvector. Being orthogonal to the constant in mass coordinates, it excites two distinct positive modes. Both relaxation poles have nonzero weight. A single pole cannot become two under time and displacement rescaling.

For an inherent trajectory one could estimate basin occupancies, reversible transition fluxes, reflecting mixing rates and internal displacement variances before fitting the crossover. Small weight dispersion and fast internal mixing would justify using the barrier-only curve **if** the coarse flux graph itself has that curve. A deep minimum that changes total basin weight or mixes slowly falls outside this guarantee. I have not established a Markov reduction or measured the required quantities in any of the molecular liquids. In particular, the result alone cannot explain why their coarse geometry should reproduce a cubic RBM.

Run `python -I -B -X utf8 check.py` to reproduce the mode test and the small-error comparison.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
