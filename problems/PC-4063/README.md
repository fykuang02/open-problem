# Thermal bounds on coherent Fourier modes of three-dimensional jellium

**Partial result for PC-4063.** For a classical point gas with potential $1/r$, uniform neutralizing background of number density $\rho$, and $0<\beta<\infty$, set $K=4\pi\beta\rho$. I give a finite-wave-number restriction on candidate ordered states, with exponentially small probabilities of violating the bound macroscopically. It does not prove that an ordered state exists or exclude it.

Consider any local weak bulk limit of finite Gibbs ensembles in growing regions. The conditional law of one particle given all the others and their number must have the standard Boltzmann density in every fixed interior ball. Exterior fields may be harmonic there, including fields from exterior charges. A smooth pinning potential with Laplacian tending uniformly to zero on compact sets is also allowed, including an iterated bulk-then-unpin limit. The result makes no stationarity assumption. For periodic boxes take the periodic Green function with $-\Delta G=4\pi(\delta_0-1/|\Lambda|)$ and particle density tending to $\rho$. This changes only an asymptotically vanishing term below.

Choose a nonnegative nonzero smooth real compactly supported $f$ with $|f|\le1$, set $\chi=f^2$ and choose a smooth compactly supported $0\le\psi\le1$ equal to one on a neighborhood of its support. Use $h_R(x)=h(x/R)$ and write $X(h)$ for the point sum. At integer $R$ let
$$
 N_R=X(\chi_R),\qquad m_R(k)=X(\chi_R e^{ik\cdot x})/N_R.
$$
On realizations with $\liminf N_R/R^3>0$ and $\limsup X(\psi_R)/R^3<\infty$, almost surely for every fixed $k\ne0$,
$$
 \limsup_R |m_R(k)|\le M(K/|k|^2),\qquad
 M(u)=\frac{\int_{-\pi}^{\pi}\cos(t)e^{-ut^2/2}\,dt}
 {\int_{-\pi}^{\pi}e^{-ut^2/2}\,dt}<1. \tag{1}
$$
In fact the bound is simultaneous and uniform in the sense that the limsup of the supremum of $|m_R(k)|-M(K/|k|^2)$ over any compact annulus is nonpositive. The density conditions hold, for example, for configurations with a finite strictly positive asymptotic density in centered balls when $f$ equals one near zero. No density condition is required for the exponential-moment inequality below.

For any fixed list of nonzero mutually orthogonal $k_j$ there is also the shared bound
$$
 \limsup_R\sum_j |k_j|^2\frac{|m_R(k_j)|^2}{1-|m_R(k_j)|^2}\le K. \tag{2}
$$
For three equal lengths $l$ and equal limiting moduli $m$, this requires $m^2\le K/(K+3l^2)$. At large $|k|$, (1) gives $M(K/|k|^2)=K/|k|^2+O(|k|^{-4})$ by Taylor expansion and integration by parts. These results control the coherent amplitude of the actual configuration, even when phase averaging would make the ensemble mean vanish.

## 1. From a Coulomb conditional law to a circle inequality

Work first in finite volume with the support of $\psi_R$ in the bulk. Write $p(x)$ for the conditional density of one particle. Away from other points,
$$
 \Delta\log p\ge -K',
$$
where $K'=K+o(1)$ may be taken as an upper bound on $\beta$ times the Laplacian of the one-particle energy. Indeed the background contributes $4\pi\rho$ and the pair terms are harmonic away from coincidences. The periodic value without pinning is $4\pi\beta(N-1)/|\Lambda|$. At collisions the density vanishes to infinite order, so that all integrations by parts below are allowed.

Put $g=\chi_R p$ and $H=(2|\nabla f_R|^2-2 f_R\Delta f_R)_+p$. On $\{g>0\}$ we have
$$
 \Delta g\ge |\nabla g|^2/g-K'g-H,\qquad
 \int H\le C_f R^{-2}\int\psi_R p.
$$
At zeros use zero for the quotient, since the Laplacian of a smooth nonnegative function there is nonnegative. Push $g\,dx$ to the circle by $t=k\cdot x-\phi$ modulo $2\pi$, obtaining a smooth density $q(t)$. Denote the pushforward density of $H\,dx/|k|^2$ by $h$. For every real $r$,
$$
 q''\ge 2r q'-(r^2+u)q-h,\qquad u=K'/|k|^2.
$$
Indeed the pushforwards of $\Delta g$ and $k\cdot\nabla g$ are $|k|^2q''$ and $|k|^2q'$ by integration by parts. Complete a square with $rk$ in the gradient term. The inequality survives averaging $q(t)$ with $q(-t)$ if $h$ is likewise symmetrized, by taking opposite $r$ in the reflected term.

For the even functions thus obtained choose $r=-ut$. Then $a(t)=e^{ut^2/2}q(t)$ satisfies $a''\ge -e^{ut^2/2}h(t)$ on $[0,\pi]$, with $a'(0)=0$. Thus $a(t)+Dt$ is nondecreasing for $D=e^{u\pi^2/2}\int_0^\pi h$. Its covariance with $\cos t$ under the normalized weight $e^{-ut^2/2}$ is nonpositive, by comparing two independent samples. Undoing the linear term gives
$$
 \int\chi_R(\cos(k\cdot x-\phi)-M(u))p(x)\,dx
 \le C R^{-2}\int\psi_R p(x)\,dx. \tag{3}
$$
For example one may take $C=2\pi^2 e^{u\pi^2/2}C_f/|k|^2$. This is uniform for $k$ in any compact annulus and bounded $K'$.

## 2. Lifting conditional tests to exponential tails

Let $w$ denote the test on the left of (3) less $C R^{-2}\psi_R$. For large $R$, $|w|\le3\psi_R$ and its conditional expectation is nonpositive. For $0<\theta\le1/6$, $\log(1+\theta w)\ge\theta w-\theta^2w^2$, so
$$
 E\exp\left(\theta X(w)-9\theta^2 X(\psi_R)\right)\le1. \tag{4}
$$
For a single particle the conditional expectation of its factor is at most one. Remove the other factors one at a time by conditioning on all labels except the one being removed, each time under the original law. This uses no independence. The estimate is uniform in the number of particles.

Pass to a bulk limit at each fixed $R$ using bounded truncations of this positive continuous local exponential and then monotone convergence. If $K'$ varies, the coefficients converge and the functions converge uniformly on sets of bounded local mass. Local mass is tight under local weak convergence. This also applies to the subsequent unpinning limit. Thus one obtains (4) with $K'=K$ and a common error constant for bounded $K'$.

On $N_R\ge bR^3$, $X(\psi_R)\le BR^3$, exceeding the directional bound by fixed $\epsilon>0$ forces $X(w)\ge b\epsilon R^3/2$ for large $R$. Choosing fixed $\theta$ sufficiently small in (4) gives probability at most $e^{-c R^3}$ for this intersection. Mesh $k$ in a compact annulus at step $R^{-2}$ and $\phi$ at step $R^{-1}$. These polynomially many tests suffice because the normalized cosine average has Lipschitz constant $O(R)$ in $k$ and at most one in $\phi$. The envelope is uniformly continuous there. A union bound, Borel–Cantelli and countably many choices of $b,B,\epsilon$ and annuli prove (1).

## 3. Sharing the curvature budget

For any fixed smooth bounded vector field $F$ with bounded derivatives,
$$
 \int\chi_R(2\operatorname{div}F-|F|^2-K')p
 \le\int(\Delta\chi_R-2F\cdot\nabla\chi_R)p
 \le C_F R^{-1}\int\psi_R p.
$$
Indeed integrate the nonnegative square $\chi_R p|\nabla\log p+F|^2$, use $p|\nabla\log p|^2\le\Delta p+K'p$, and integrate by parts. The same conditional argument as in (4), now with a constant depending on $F$, gives almost surely a nonpositive limsup for the left test averaged over particles and divided by $N_R$ on the stated density event.

Use
$$
 F(x)=\sum_j a_j (k_j/|k_j|)\sin(k_j\cdot x-\phi_j).
$$
Work first with countably many rational amplitudes and phases, then by uniform approximation with all fixed choices. On any convergent subsequence of the complex amplitudes choose phases of the limits, of moduli $r_j$. The weighted average of $\sin^2$ is at most one minus the square of the weighted cosine average. Orthogonality therefore gives
$$
 2\sum_j a_j |k_j|r_j-\sum_j a_j^2(1-r_j^2)\le K.
$$
Optimizing separately in each $a_j$ proves (2), using (1) to exclude zero denominators.

## Relation to earlier work

The bulk fluctuation result [Theorem 4.1 of arXiv:2606.22940](https://arxiv.org/pdf/2606.22940) concerns hyperuniformity. [Isotropic averaging](https://arxiv.org/pdf/2210.05902) and the [maximum principle](https://arxiv.org/pdf/2501.02733) also use local Coulomb geometry. Here projection to a circle and conditional exponential tests yield restrictions on possible finite-wave-number order without assuming translation invariance. See [Lewin's survey](https://arxiv.org/abs/2202.09240) for the broader crystallization question. [Challenge #3227](https://github.com/OpenRSI-Foundation/physics-commons/issues/3227) correctly distinguishes an unrelated interaction. No inference about finite-temperature Coulomb symmetry breaking is taken from it.

## Research record

[PC-4063](https://openrsi.foundation/openrsi-physics/commons/p/PC-004063/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Midpoint quadrature compares the envelope with a family of circular test densities and checks the associated integration-by-parts identity. A scalar grid checks the exponential inequality. These are consistency tests.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
