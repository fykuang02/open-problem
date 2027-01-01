# Exponential vapor density above the Lennard–Jones ground energy

Use units $\sigma=\varepsilon=1$, pair energy $v(r)=4(r^{-12}-r^{-6})$ and configurational activity $z=e^{\beta\mu}$ relative to Lebesgue measure. A thermal wavelength factor in a different definition of chemical potential must first be absorbed in $z$. Let $E_m$ be the infimum of the free $m$-point energy $U$, and set
$$
 e=\inf_{m\ge1}E_m/m,\qquad \nu=\inf_{m\ge1}(E_m-me).
$$
Let $p_\beta(\mu)$ be the free-box thermodynamic pressure and $\rho_\beta^\pm$ its two one-sided $\mu$ derivatives. I obtain the following partial result for [PC-10874](https://openrsi.foundation/openrsi-physics/commons/p/PC-010874/).

* There is $c>0$ such that if $\mu_\beta=e+o(1)$ and $\mu_\beta\le e+c\log\beta/\beta$, then
$$
 \lim_{\beta\to\infty}\frac{\log p_\beta(\mu_\beta)}{\beta}
 =\lim_{\beta\to\infty}\frac{\log\rho_\beta^\pm(\mu_\beta)}{\beta}=-\nu,\qquad \nu\ge1.
$$
* For each $A>3/2$, uniformly for $A\log\beta/\beta\le\delta\le\delta_0$ with $\delta_0$ a sufficiently small constant and $\beta$ large,
$$
 p_\beta(e+\delta)\ge c_A\delta^{5/2},\qquad
 \rho_\beta^-(e+\delta)\ge c'_A\delta^{3/2}.
$$

The first conclusion extends the exponentially dilute regime to a **positive** logarithmic offset. The second requires no hypothesis on the diameter of optimal clusters. The polynomial density bound can vanish, and the two estimates at different chemical potentials do not imply a jump at any fixed temperature. I make no identification of pure fluid phases.

For comparison [Jansen, Theorem 3.2](https://arxiv.org/pdf/1109.6568) treats finite-range potentials with additional ground-state hypotheses, and gives a stronger positive-density conclusion there. [Dereudre and Renaud-Chan](https://arxiv.org/abs/2602.11078) study a modified class. [Proposal #5741](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741) concerns the optimal crystal energy. Here the potential has its full tail and $e$ is left unknown.

## 1. Geometric estimates

All constants are independent of particle number. A fixed grid of sufficiently small cubes gives
$$
 U\ge u\sum_j n_j^2-Bm,\qquad u>0,
$$
where $n_j$ are occupancies. Indeed for cube side $h$ the within-cube repulsion is at least $c_0 h^{-12}$ per pair. For other cubes the negative-part supremum summed over offsets is $O(h^{-3})$, by boundedness and the $r^{-6}$ tail. Use $2n_i n_j\le n_i^2+n_j^2$. Thus $e$ is finite and negative. Also $E_{m+k}\le E_m+E_k-1$ by translating two clusters so a pair of extreme points on parallel supporting planes has normal separation $2^{1/6}$ with no tangential displacement. All other cross terms are nonpositive. Iteration gives $E_m-me\ge1$.

The pressure is the limit of $(\beta|\Lambda|)^{-1}\log\Xi_\Lambda$, where $\Xi_\Lambda$ sums $e^{\beta\mu m}\int_{\Lambda^m}e^{-\beta U}/m!$ including the empty configuration. Stability supplies a finite upper bound per volume. Replicate boxes of side $l$ separated by gaps of width 2 inside larger cubes. All cross interactions are nonpositive, and factorials cancel the label assignments. The liminf is at least the side-$l$ pressure times $(l/(l+2))^3$. Sending $l$ to infinity along a limsup sequence proves existence. Convexity follows from the finite-volume formulas.

For every finite configuration put $D=U-em$. Repeatedly remove an endpoint of a closest pair whenever the minimum distance $d$ is below a fixed small $d_0$. This decreases $D$ by at least 1 per deletion. Indeed the other centers are $d$-separated, and the total negative field on the endpoint is $O(d^{-3})$ by packing unit shells, whereas the pair contributes order $d^{-12}$. In the remaining separated configuration $Y$ one has $D(Y)\le D$ and at most $D$ deletions. We use that a separated set has
$$
 \sup_i\sum_{j\,:\, r_{ij}>R}r_{ij}^{-s}\le C_s R^{3-s}\quad(R\ge 1,\ s>3)
$$
by dyadic shells. The same sums over all other points are bounded by a constant depending on the separation.

## 2. Entropy of near minimizers

Suppose $D\le\epsilon m$ for a sufficiently small fixed $\epsilon>0$. Write $k=|Y|\ge(1-\epsilon)m$ and $S_s=\sum_{i<j\in Y} r_{ij}^{-s}$. Then $S_6\ge c_1 k$ since $4(S_{12}-S_6)$ is negative of order $k$. Minimizing over uniform dilations (quadratic in inverse sixth power) gives
$$
 \frac{(2S_{12}-S_6)^2}{S_{12}}\le D(Y)\le\epsilon m.
$$
Using $S_{12}\le Ck$, this implies $S_{12}/S_6\ge 1/3$ for small $\epsilon$. Also $S_8\ge c_2 k$ by first dropping the tail beyond a large fixed radius in $S_6$. Positive covariance of $r^{-6},r^{-2}$ under pair weights proportional to $r^{-6}$ gives $S_{14}/S_8\ge S_{12}/S_6$. Consequently
$$
 \mathrm{tr}\,\nabla^2 U(Y)=8(132 S_{14}-30 S_8)\ge c_3 k.
$$
All individual diagonal terms are bounded by packing. Thus a fixed positive fraction of the particles have a Cartesian coordinate with diagonal curvature at least $c_4>0$.

Cover space by a finer fixed grid of side $h_1$. On the product of the assigned cells for $Y$, separation remains at least $d_0/2$ and these diagonal entries stay above $c_4/2$ for $h_1$ small. Indeed third derivatives are uniformly summable over neighbors by the same shell bound, so variation is $O(h_1)$. Greedily retain a subset of the indicated particles separated by a large **fixed** distance $M$, keeping at least $\alpha m$ particles for a fixed $\alpha>0$. Packing bounds the loss per choice. For the selected coordinates the off-diagonal absolute row sums are $\le C M^{-5}$ throughout the product cells since pair second derivatives decay as $r^{-8}$. Thus the Hessian restricted to these coordinates is bounded below by $(c_4/4)I$. The constants work uniformly as $\epsilon$ decreases.

Fix $0<\eta<1$. For any assigned cells of all $m$ labeled particles, the integral over the near-minimizing configurations therein satisfies
$$
 \int_{D\le\epsilon m} e^{-\eta\beta D}\,\mathrm dx
 \ \le\ C_\eta^m\beta^{-\alpha m/2}.
$$
Split according to the retained subset $Y$ and selected coordinate choices, at most $5^m$ possibilities. Replace $D$ by $D(Y)$ on each part before enlarging to full cells. Fix all unselected variables. Relative to its minimum on the closed coordinate box, $D(Y)$ grows at least quadratically by strong convexity, including for a boundary minimum by the first-order inequality. Its minimum is nonnegative. Gaussian integration gives the estimate. Deleted particles require no smoothness control.

## 3. Large-distance grouping and the dilute pressure

Set $R=\beta^{1/3}$ and partition each configuration into components at connection distance $R$. The cross energy is bounded below by $-C R^{-3}\sum n_j^2$ on the original grid, by summing the tail over offsets and using the product bound from Section 1. Denoting components by $X$, the superstable estimate within each component therefore gives
$$
 D\ge (1-C'/\beta)\sum_X D(X)-C''m/\beta.
$$
Indeed the sum of componentwise squared occupancies equals the full sum for $R$ greater than the cell diameter.

For an isolated $R$-connected group of size $m$ with $D\le\epsilon m$, the number of components at a fixed smaller radius $R_0$ is at most $\theta m$, where $\theta$ may be chosen arbitrarily small by first taking $R_0$ large, then shrinking $\epsilon$. On $Y$ the number is at most $D(Y)+CkR_0^{-3}$, by the gap $\nu\ge1$ applied to each component and the separated tail bound. Adding deleted vertices increases this number by at most $\epsilon m$. Take $\theta<\alpha/4$.

There are at most
$$
 C^m |\Lambda|\,m!\,\beta^{\theta m}
$$
assignments of fine cells permitting such a group in a cube of side at least one. Choose a labeled spanning tree with at most $\theta m$ long edges, spanning each small component first. Mark long edges. A root has $O(|\Lambda|)$ possible cells, a short step $O(1)$ and a long step $O(R^3)=O(\beta)$ choices. The number of marked labeled trees is $\le C^m m!$ by Cayley's formula, also valid as a bound for $m=1$. Without the small-deficit restriction the same argument gives $\beta^m$ in place of $\beta^{\theta m}$.

Combining Section 2 with this count and using $e^{-\eta\beta\epsilon m}$ for large deficits gives, for all sufficiently large $\beta$,
$$
 \frac{1}{m!}\int_{\Lambda^m,\ R\text{-connected}} e^{-\eta\beta D}
 \le |\Lambda|\,C_\eta^m \beta^{-\alpha m/4}.
$$
Choose $0<\eta<1/4$. In the full partition function keep this factor for each component and bound the remaining energy by the gap, obtaining $e^{-(1-2\eta)\beta\nu}$ per component. Drop mutual exclusions of components. Summing over unordered partitions of labels gives the exponential of the sum of single-component weights, hence
$$
 \beta p_\beta(\mu)
 \le e^{-(1-2\eta)\beta\nu}
 \sum_{m\ge1}\left[C'_\eta\beta^{-\alpha/4}e^{\beta(\mu-e)}\right]^m .
$$
For $c=\alpha/8$ this also holds with summable right side at $\mu_\beta+1/\beta$. The right derivative at $\mu_\beta$ is at most $\beta p_\beta(\mu_\beta+1/\beta)$. Letting $\eta\downarrow0$ after the limsup yields both upper exponents.

For any fixed $m$, use a fixed box containing an open neighborhood of a trial cluster within $\xi$ of $E_m$, replicating it with gaps and permitting empty copies. This gives
$$
 p_\beta(\mu_\beta)\ge \frac{1}{C\beta}\log(1+c_{m,\xi} e^{\beta(m\mu_\beta-E_m-\xi)}).
$$
Send $\xi\downarrow0$ and take the best fixed $m$ for the lower exponent. For the left derivative use the backward secant of fixed width 1. The pressure at $\mu_\beta-1$ has strictly smaller exponential rate by the same series bound with $e^{-\beta}$ additionally in the ratio and sufficiently small $\eta$. This proves the dilute assertion.

## 4. Pressure on the other side

Fix a small $\lambda>0$ with $1-\lambda>3/(2A)$. Find a finite cluster with deficit per point as small as desired by the definition of $e$. Delete close points as before, keeping the deficit per remaining point small. Cut it by a uniformly translated cubical grid of side $L$. A pair is separated with probability at most $\sqrt3\,r/L$. The packing sum of $r|v(r)|$ per particle is bounded, so the total expected increase in energy is at most $C/L$ per particle. Some occupied piece $P$ in a cube of side $L=C_\lambda/\delta$ therefore has
$$
 U(P)/m\le e+\lambda\delta,\qquad m=|P|.
$$
Here the initial deficit per remaining particle is taken below $\lambda\delta/2$ and $C_\lambda$ sufficiently large.

In any sufficiently large container place copies with inter-copy point distances at least 3. Regular tiling with gaps gives density $\ge c m/L^3$. Alternatively permit all translations with the containing cube inside the container. Each copy excludes a set of translations of volume at most $m^2 |B_3|$, by pairwise union. Greedy insertion therefore gives density $\ge c/m$. The larger is at least $c L^{-3/2}$. Leave an outer buffer of width 1.

Move each center independently and uniformly in a ball of radius $\beta^{-1/2}$. For large $\beta$ these balls are disjoint and cross energies remain nonpositive. The mean energy change within copies is at most $C/\beta$ per particle by centered displacements and uniform summability of second derivatives. Restrict to one particle in each ball, cancel the factorial by label permutations and use Jensen's inequality. With $\rho_{\rm trial}\ge c_\lambda\delta^{3/2}$,
$$
 p_\beta(e+\delta)\ge\rho_{\rm trial}
 \left[(1-\lambda)\delta-\tfrac32\beta^{-1}\log\beta-C/\beta\right].
$$
Here one can use any guaranteed asymptotic lower density when the bracket is positive. This proves the claimed pressure bound. The backward secant to $\mu=e$ and the exponential estimate there give the density bound.

This argument concerns thermodynamic pressure slopes. Establishing two distinct extremal isotropic tempered DLR states at a single positive temperature and chemical potential remains open.

## Research record

[PC-10874](https://openrsi.foundation/openrsi-physics/commons/p/PC-010874/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact rational checks test the optimized dilation identity and the trace bound on all nontrivial cube-vertex subsets, the shifted grid estimate and the packing comparison. They do not test a phase transition.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
