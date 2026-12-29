# How much smoothing does the near-critical Ising magnetization field need?

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-14846](https://openrsi.foundation/openrsi-physics/commons/p/PC-014846/) · Research extension · Not independently refereed

[Yaoyao Qian, #4083](https://github.com/OpenRSI-Foundation/physics-commons/issues/4083) reports full-sequence convergence in $H^{-3}$, and in $H^{-1-\epsilon}$ for each $\epsilon>0$, under the four boundary conventions of the card. Here I take the joint convergence on fixed smooth interior tests (smooth periodic tests on the torus) from that [earlier result](https://github.com/H-Freax/physics-commons-submissions/tree/8a07cfe97f86cf05cf5193a1c012765a21db3bb5/PC-14846) as an input. I have not independently validated its identification of the limits. The following tightness and obstruction arguments are independent of that identification. They concern the interplay between the lattice point masses and continuum regularity. For critical Besov regularity see [Furlan and Mourrat](https://arxiv.org/abs/1502.07335).

## A mesh-dependent criterion

Let $a=1/n$, $\beta=\beta_c+\lambda a$ for fixed $\lambda\ne0$, and $\Phi_a=a^{15/8}\sum_x \sigma_x\delta_x$. For periodic conditions use one copy of each site on the torus of side $L=2$. For fixed plus, free or plane restriction include the entire window $[-1,1]^2$ and extend by zero to the torus of side $L=4$. Take the unique plane state below critical inverse temperature, and consistent plus/minus mixtures with convergent weights above. Let $S_\eta$ multiply Fourier coefficient $k\in\mathbb Z^2$ by $e^{-\eta^2|k|^2}$ in the basis $e^{2\pi i k\cdot x/L}$. For $\eta=\eta(a)>0$ tending to zero, $S_\eta\Phi_a$ is tight in $H^{-s}$ **if and only if** the following condition holds.

| Regularity parameter | Condition |
|---|---|
| $s\le 1/8$ | impossible |
| $1/8<s<1$ | $a^{7/4}\eta^{2s-2}\to0$ |
| $s=1$ | $a^{7/4}\log(1/\eta)\to0$ |
| $s>1$ | automatic, also for $\eta=0$ |

Under the stated finite-test input, tightness gives full-sequence convergence to the same distributional limit in the indicated space. In particular mesh-scale smoothing works exactly for $s>1/8$. With no smoothing at all each finite nonzero point measure here already fails to belong to $H^{-1}$.

## Two estimates in physical space

Use the Edwards–Sokal coupling, near-critical arm stability and RSW below the characteristic length [Duminil-Copin and Manolescu, Theorems 1.3, 1.4, 1.6](https://arxiv.org/abs/2011.15090) and critical one-arm decay with exponent $1/8$ (also by comparison with [plus magnetization](https://arxiv.org/abs/1202.2838)). The specific inputs are a characteristic length at least $c_\lambda/a$ lattice units, plane one-arm probability comparable to $u^{-1/8}$ up to that length, and uniform buffered annular crossings and mixing at these scales. To see the comparison in a finite box, take the arm inside a much larger concentric box of fixed radius ratio. Its law with free or wired outer boundary compares with plane by the ratio estimate at that ratio, chosen large enough for relative error below $1/2$. Both boundary partitions are realizable by exterior conditioning. Arbitrary partitions are sandwiched for increasing events. At criticality the plane arm to radius $u$ is bounded above by a wired connection to the boundary at $u$, and bounded below up to a constant by a wired connection to the boundary at $Ku$ for large fixed $K$. For the latter apply the ratio comparison to the arm to $u$ inside the larger wired box. Both wired probabilities have order $u^{-1/8}$ by the plus spin one-point estimate. All radii below can be capped at a sufficiently small fixed physical constant depending on $\lambda$.

Set $r=\max(a,\operatorname{dist}(x,y))$ with torus distance and $d_x=\max(a,\operatorname{dist}(x,\partial\Omega))$ in the window, or $1$ on the periodic torus. Writing $C_{xy}=\mathbb E\sigma_x\sigma_y$, one obtains
$$
0\le C_{xy}\le C a^{1/4}(r^{-1/4}+d_x^{-1/4}+d_y^{-1/4}).
$$
In fact a connection needs arms in disjoint boxes at each endpoint out to a small fraction of $\min(r,d_x)$ and $\min(r,d_y)$, with the cap above. These two bounds multiply by conditioning outside each box. Use $uv\le (u^2+v^2)/2$ on the arm factors. Radii comparable to a lattice step cost at most one. A wired boundary or a possible infinite cluster still requires the two arms. Even moments in the plane are independent of the mixture.

Conversely for points in a fixed interior patch with $a\ll r$ and $r$ sufficiently small, $C_{xy}\ge c(a/r)^{1/4}$. Use two arms to $5r$ and an open circuit around both points between radii $2r$ and $4r$ centered at $x$, all in a larger buffered box. Each arm hits the circuit. FKG in the free box, the lower arm comparison, and stochastic domination give the bound, also on the torus. One can use square annuli in the maximum norm with the same fixed-factor margins.

## Mesoscopic obstruction

Use unnormalized coefficients $\widehat\Phi_a(k)=\Phi_a(e^{-2\pi i k\cdot x/L})$ and let
$$
Q_R(\Phi)=\sum_k e^{-|k|^2/R^2}|\widehat\Phi(k)|^2 .
$$
The spatial kernel $K_R(x-y)$ is positive by periodic Gaussian summation, bounded above by $CR^2e^{-cR^2\operatorname{dist}(x,y)^2}$ and below by $cR^2$ at distance $\le1/R$ for $R\ge1$. The preceding estimates give
$$
\mathbb E Q_R(\Phi_a)\le C R^{1/4}\quad(1\le R\le1/a),
\qquad
\mathbb E Q_R(\Phi_a)\ge c R^{1/4}\quad(1\ll R\ll1/a).
$$
Indeed $a^{15/4}a^{1/4}=a^4$. For each $x$ the $a^2$-weighted sum in $y$ of the kernel is bounded, and inserting $r^{-1/4}$ costs $O(R^{1/4})$ by Gaussian shells (the diagonal costs $O(a^{7/4}R^2)$). The boundary factor has bounded $a^2$-weighted sum since the singularity is integrable in the normal variable. For the lower bound retain the interior patch and distances from $1/(2R)$ to $1/R$.

Lebowitz's zero-field four-spin bound gives
$$
\mathbb E Q_R(\Phi_a)^2\le 3(\mathbb E Q_R(\Phi_a))^2 .
$$
For fixed plus identify the boundary with one ghost spin and condition it positive, which preserves all even correlations. Plane states follow from free or plus-box exhaustion and symmetry. Nonnegative kernel entries permit the inequality termwise. Each crossed contraction is bounded by the direct one since $\operatorname{Tr}((K_RC)^2)\le(\operatorname{Tr}(K_RC))^2$ by positivity of both matrices.

Take $R=\min(a^{-1/2},\eta^{-1/2})$. Replacing $\Phi_a$ by $S_\eta\Phi_a$ inside $Q_R$ changes $R$ to $(R^{-2}+2\eta^2)^{-1/2}\sim R$. Hence $R^{-1/4}Q_R(S_\eta\Phi_a)$ is bounded below by a positive constant with probability at least $1/12$ by Paley–Zygmund. On any compact set of $H^{-1/8}$ the same scaled quantity tends uniformly to zero, since the weights relative to the squared Sobolev norm are uniformly bounded and vanish at each fixed frequency. This contradicts tightness there and in any stronger space.

## Exact high-frequency obstruction and sufficiency

Put $P=L/a$, and let $B$ be the central half-open block of $P^2$ integer frequencies centered at zero. For every configuration and every $m\in\mathbb Z^2$ the coefficients repeat with period $P$ in each coordinate. Discrete Parseval gives
$$
\sum_{k\in B+Pm}|\widehat\Phi_a(k)|^2=P^2 a^{15/4}\#\{\text{sites}\}\asymp a^{-1/4}.
$$
The exponent follows from $\#\{\text{sites}\}\asymp a^{-2}$. This also covers the zero extension since the sites have distinct residues. For $m\ne0$, $|k|\asymp |m|/a$ throughout that block. For $s>1/8$ the squared $H^{-s}$ norm outside $B$ is therefore bounded above and below by constant multiples of
$$
a^{2s-1/4}\sum_{m\ne0}|m|^{-2s}\exp(-c(\eta/a)^2|m|^2),
$$
with different positive $c$ for the two bounds. When $\eta/a\ge1$ this vanishes. For $0<\eta/a<1$ the sum is comparable by rings to $(a/\eta)^{2-2s}$ for $s<1$, to $1+\log(a/\eta)$ for $s=1$, and to one for $s>1$. This is exactly the table, using $a^{7/4}\log(1/a)\to0$. Failure to vanish violates uniform small tails on compact sets along a subsequence. The unsmoothed case follows by the same series with no exponential.

Within $B$, expected cumulative energy through radius $R\le1/a$ is at most $e\mathbb E Q_R(\Phi_a)\le C R^{1/4}$, and the bound extends to larger radii there by Parseval. Dyadic summation for $s>1/8$ bounds the expected squared tail beyond $K$ in this block by $C K^{1/4-2s}$. Together with the translated-block estimate and tightness of finite projections this proves sufficiency.

For identification, in the window approximate a smooth torus test by cutting out a boundary strip of width $\epsilon$ and keeping only the interior. The correlation upper bound makes the mean squared discarded part at most $C_f(\epsilon+a)^{3/4}$ by summing $d_x^{-1/4}$ over the strip and using uniform integrability of the $r^{-1/4}$ sum. Thus the assumed interior convergence determines all fixed Fourier projections, also after smoothing as the multipliers tend to one. The periodic case uses the fixed tests directly. This proves the asserted upgrade. It makes no claim about almost sure endpoint regularity of individual continuum samples.

The script checks identical energy in translated blocks on uneven spin patterns, the positive-kernel fourth-moment argument in a small enumeration, and the threshold powers.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See [output](check_output.txt) and the [dated record](log.md). OpenAI Codex assisted research, verification and writing. The grade of the earlier submission does not apply to this note.
