# A size-resolved lower bound across the lattice-tree critical window

**PC-91715, partial result.** Work in sufficiently high fixed dimension with nearest-neighbor bonds, as in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/17976). The restriction to sufficiently large dimension is needed for the published infinite-lattice inputs below. Write $V=r^d$, $N=\sqrt V$, and let $a_m$ count infinite-lattice trees containing the origin with $m$ bonds. Define $c_d>0$ by
$$
(m+1)a_m z_c^m\sim c_d m^{-1/2},\qquad
\alpha=1-\left(\frac{z_c}{1+z_c}\right)^2.
$$
For **every** fixed real $s$ we obtain
$$
\liminf_{r\to\infty}V^{-1/4}\chi_r(z_c+s/N)
\ \ge\ c_d\int_0^\infty x^{-1/2}e^{sx/z_c}
              (1-\alpha x^2/2)_+\,dx. \tag{1}
$$
The coefficient $\alpha<1$ includes a correction for contacts grouped in adjacent pairs. If the proposed profile with constants $A_d,B_d$ exists for every real $s$, then necessarily
$$
 B_d/\sqrt{A_d}=c_d\sqrt{z_c},\qquad
 A_d\ge 1/(z_c\sqrt\alpha)>1/z_c. \tag{2}
$$
In particular the independent uniform birthday-collision factor $\exp(-x^2/2)$ in the variable $x=(m+1)/N$ cannot be the limiting attenuation in this model.

## 1. Infinite-lattice inputs and a periodic sum

Use $G_z(y)=\sum_{T\ni0,y}z^{|E(T)|}$ in infinite volume and $\chi(z)=\sum_yG_z(y)$. The coefficient asymptotic above is the nearest-neighbor, sufficiently-high-dimensional result of Hara and Slade (The number and size of branched polymers in high dimensions, Theorem 1.1), recalled in [Fitzner and van der Hofstad, §1.4, (1.16)](https://arxiv.org/pdf/1905.02785#page=9), with the critical growth factor restored. We also use the nearest-neighbor lace expansion in [Hara, Theorem 1.1, Proposition 1.3 and Lemma 1.7](https://arxiv.org/pdf/math-ph/0504021). We take $d$ sufficiently large for these results and the smallness hypothesis of the latter lemma, and at least 30. Constants below may depend on $d$.

We first prove the uniform estimate, for $0<z<z_c$ close to $z_c$,
$$
 S_r(z):=\sum_{u\in\mathbb Z^d\setminus\{0\}}G_z(ru)
       =\chi(z)/V+O(r^{2-d}). \tag{3}
$$
Indeed $\widehat G_z=g/F$ where $g=G_z(0)+\widehat\Pi_z$ and $F=1-2dz\widehat Dg$, with $\widehat D$ the simple-walk multiplier. Here $F(0)>0$ by the susceptibility identity and positivity of $g(0)$ from the lace bound. By (1.24) in Hara, $F(k)\ge c|k|^2$ on the Fourier cube. Since $G_z\le G_{z_c}\le C(1+|y|)^{2-d}$, Lemma 1.7 with exponent $d-2$ gives
$$
 |\Pi_z(y)|\le C(1+|y|)^{-2d+8}.
$$
Consequently $g,F$ have uniformly bounded ordinary derivatives through order $d-9$, and uniformly bounded $L^2$ derivatives through order $d+1$ by Parseval ($2(d+1)-4d+16<-d$). Also $\nabla F=O(|k|)$ by symmetry.

Choose a smooth cutoff $\eta_r$ equal to one for $|k|\le 1/r$ and zero for $|k|\ge 2/r$, obtained by rescaling one fixed function. On the grid of spacing $2\pi/r$, $\eta_r\widehat G_z$ contributes only the zero mode, of weight $\chi(z)/V$, while its normalized integral is $O(r^{2-d})$.

For $f=(1-\eta_r)g/F$ we claim $\|\partial_i^{d+1}f\|_1=O(r^3)$ for every coordinate. Here are the derivative details. Terms using only derivatives of order at most $d-9$ on individual factors $g,F$ are bounded by $C|k|^{-2-(d+1)}$ outside the removed ball. This follows since each differentiated denominator factor of order $j$ divided by $F$ costs at most $C|k|^{-j}$ and cutoff derivatives obey the same power bound. Integrating gives $O(r^3)$. In every remaining term a single derivative of order $j\ge d-8$ occurs, since two would exceed the available order. The other derivatives total at most 9. After removing that one $L^2$ factor, the remaining expression costs at most $C|k|^{-4-9}$ near zero, which has bounded $L^2$ norm in the indicated dimensions. Cauchy–Schwarz finishes this estimate. For each fixed subcritical $z$ the denominator is bounded away from zero. The differentiations can be justified by smooth periodic approximation in the two norms just used, or by the Sobolev product and chain rules.

Integration by parts in a largest coordinate yields Fourier coefficients bounded by $Cr^3|y|^{-d-1}$ for $y\ne0$. Thus Fourier summation is absolute, and the difference of grid average and normalized integral of $f$ is $O(r^3 r^{-d-1})$. For $\widehat G_z$ that difference is exactly $S_r(z)$ by absolute summability of $G_z$. This proves (3).

## 2. Count colliding marks before conditioning

An origin-rooted torus tree lifts uniquely to an origin-rooted lattice tree by traversing its unique paths, for $r\ge3$. The image consists exactly of trees having no unordered pair of distinct vertices congruent modulo $r$. Bond specification matters here. Write $X(T)$ for the number of such pairs in an infinite-lattice tree.

At $x=(m+1)/N$ put mass $N^{-1/2}(m+1)z_c^m$ for each origin-rooted lattice tree with $m$ bonds. Denote the resulting locally finite measure by $\mu_r$, the same measure weighted by $X$ by $\lambda_r$, and its restriction on the tree space to $X=0$ projected to $x$ by $\nu_r$. Then
$$
\mu_r\longrightarrow \mu(dx)=c_d x^{-1/2}dx,\qquad
\lambda_r\longrightarrow \tfrac12 x^2\mu(dx) \tag{4}
$$
vaguely on $[0,\infty)$. The first claim follows by Riemann sums, also with any exponential damping $e^{-tx}$, $t>0$.

For the second claim first consider the measures obtained from $\lambda_r$ by multiplying by $2/x^2$. Their Laplace transforms are exactly
$$
 N^{3/2}e^{-t/N}S_r(z_c e^{-t/N}).
$$
To see this, partition the finite trees into translation classes. A class of size $m+1$ vertices gives $m+1$ rootings, while the coefficient of $S_r$ counts precisely $2X$ in that class, one rooting for each first endpoint of each ordered collision. The claimed identity follows by cancellation of both size factors. By (3) these transforms differ from the transforms of $\mu_r$ by $O(r^{2-d/4})=o(1)$. Convergence of the measures follows by exponential tilting at any fixed positive parameter and the continuity theorem for Laplace transforms of finite measures. Multiplying by $x^2/2$ gives (4). This argument requires no differentiation of the error in (3).

## 3. A contact correction

Fix the positive first coordinate direction $e$. For each colliding pair $\{a,b\}$ mark a successor if $a+e,b+e$ are both vertices. They then form a colliding pair as well. Let $Y$ count such successor links. The directed graph of pairs consists of disjoint finite paths (injective translation, strictly increasing first-coordinate sum). Thus
$$
 \mathbf 1_{\{X>0\}}\le X-Y.
$$
Write $\sigma_r$ for the measure weighted by $Y$ instead of $X$. For any continuous compactly supported $\varphi\ge0$,
$$
 \lambda_r(\varphi)\le (1+1/z_c)^2\sigma_r(\varphi)+o(1). \tag{5}
$$
Indeed, from each tree with a marked pair, add as leaves any missing vertices among $a+e,b+e$, each joined to its predecessor. These vertices are distinct and are not marked endpoints, since $r\ge3$. Keep the original pair marked. Given an output successor link, each subset of the two successor vertices can have been added in at most one way by this rule. The original to final mass ratio is at most $z_c^{-j}$ for $j$ additions, since the size factor can only increase. The argument of $\varphi$ changes by at most $2/N$. Uniform continuity gives the error in (5) because $\sigma_r\le\lambda_r$ and (4) bounds masses on enlarged compact sets.

Every vague subsequential limit $\nu$ of $\nu_r$ therefore satisfies
$$
 (1-\alpha x^2/2)_+\,\mu(dx)\le\nu(dx)\le\mu(dx).
$$
Such subsequences exist by local domination. On bounded size intervals the fugacity ratio $(1+s/(Nz_c))^m$ converges uniformly to $e^{sx/z_c}$. Restrict to a compact interval containing the positive part's support, or apply a continuous cutoff, to obtain (1) even for positive $s$.

## 4. Implications for a profile

For negative $s$, exponential damping makes the tails uniformly negligible by the coefficient bound. Hence the proposed identity fixes the Laplace transform of any $\nu$ above. Substitution of $x=A_d z_c y$ in the proposed integral and uniqueness imply
$$
 \nu(dx)=\frac{B_d}{\sqrt{A_d z_c}}x^{-1/2}
         \exp\left(-\frac{x^2}{2A_d^2z_c^2}\right)dx.
$$
The two measure bounds force equality of the leading constants at zero and then bound the second-order deficit there, giving (2).

## Scope and verification

[Liu and Slade's Conjecture 1.4](https://arxiv.org/pdf/2412.05503v2#page=5) motivates the target. [Their companion paper, Theorem 1.3](https://arxiv.org/abs/2412.05491v2) treats spread-out models on the subcritical side. The result here gives an explicit lower envelope at all fixed window positions for sufficiently high-dimensional nearest-neighbor trees and a strict constraint on the proposed scale via adjacent collisions. It does not prove a profile, tightness on the positive side, or an extension to every $d>8$.

Run `python -B check.py` to check the lift counts, rerooting identity, and weighted contact insertion on small exact instances. Those finite identities apply in low dimension too. The numerical checks do not establish the lace estimates or the scaling limit.

## Research record

[PC-91715](https://openrsi.foundation/openrsi-physics/commons/p/PC-091715/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact origin-rooted tree and torus counts agree after collision exclusion on the side-3 square torus through five edges. Rerooting and 1009 successor-link bounds passed.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
