# H6 · Moving two common-field boundaries during cooling

With the notation and hypotheses of the [cooling argument](../h6/PROOF.md), including every fixed pair of spin counts, the sufficient temperature can be lowered to
$$
T_*=0.244694,\qquad \lambda=1.0000008,\qquad \lambda/4=0.2500002 .
$$
This extension addresses [PC-4354 H6](https://openrsi.foundation/openrsi-physics/hubbard-2d/H6/). It uses the field certificates of [Xiao Huang, #9451](https://github.com/OpenRSI-Foundation/physics-commons/issues/9451) and the analytic inputs specified in the cooling proof. Here $t=0.245$ denotes the temperature knot. The hopping is one. Every decimal in an inequality is rational. The H6 milestone $0.20$ remains open.

## 1. The projected residual

Keep the full identity (2) of the cooling argument. The first vertices of strips 4 and 5 dominate the final comparison. We compute the spin projection of the negative residual at these two vertices exactly, before estimating its expectation. The charge coefficients, entropy terms and stationary identities are unchanged. [residual.py](residual.py) extracts the two integer tables from the checked base contractions. Each has 189,299 terms including the constant. All operators here are implicitly replaced by their Hermitian parts. Only expectations in the spatially symmetrized state are needed.

Use the same initial grouping as in the base proof. First collect the terms fitting a three-by-two rectangle and then the remaining terms fitting a six-site line. Group the rest by their support modulo square symmetries and translations. Within each group average every term over all admissible placements with its own denominator. These transformations commute with spin rotations. The two special groups and every remaining support have at most six sites. The sorted lists for the creators and annihilators both use increasing mode indices, with the two spins adjacent at each site. A site with both spins on the same list has determinant one under rotation. Leave it unchanged.

For the remaining slots, place creation up and annihilation down in the first class, creation down and annihilation up in the second class. The classes have equal size $h$ because the term has magnetic weight zero. In a real polar rotation the contribution at weight zero must flip the same number $m$ in each class. The sign is $(-1)$ to the number of flipped down spins in the chosen convention. The opposite rotation convention gives the same sign because $2m$ flips occur. With $v=\sin^2(\theta/2)$ the polar part of Haar measure becomes uniform on $[0,1]$. The signed spin projection of the base proof gives the exact coefficient
$$
\int_0^1 (4-6v)v^m(1-v)^{h-m}\,dv
 =\frac{4h+2-6m}{(h+1)(h+2){h\choose m}} .
$$
Spin rotations preserve the local order of the surviving singleton slots. The two azimuthal integrations project onto magnetic weight zero. This also explains why the procedure works for unequal spin densities. It acts on the observable. The state used **after** the calculation is positive.

[project.py](project.py) combines all integer coefficients of a term and its adjoint with the same Hermitian part, then rounds in units $1/D$, $D=2^{52}$. Reversing both lists of the same length produces sign $+1$. Sum the absolute rounding errors using the unit operator-norm bound on each term. Use the transition rule of the base proof for spectator occupations, with both orientations and denominator $2D$. In each sector use a positive diagonal similarity and an absolute off-diagonal row bound, or add a rational positive Gram factor before taking the row bound. [The independent audit](../h6staraudit/README.md) proves the integer range estimates and implements separate Casimir and direct Fock checks.

## 2. Simultaneous bound for separated pairs

There are 41 two-site displacement orbits outside the initial rectangle and line. For each spin define
$$
 P_{x0}=1-n_{x,-\sigma},\quad P_{x1}=n_{x,-\sigma},\quad
 d_{xa}=c_{x\sigma}P_{xa},\qquad p_a=\omega(P_{0a}).
$$
Every hop between the two sites times any subset of the two opposite-spin occupancies expands into these two channels. For a common set $R$ of size $m$ and differing mode indices $i,j$, the sign relative to $c_i^\dagger c_j\prod_{r\in R} n_r$ is
$$
 (-1)^{\#\{r\in R:r>i\}+\#\{r\in R:r>j\}+m(m+1)/2}.
$$
This follows by moving the two differing labels to the ends of their respective lists and then reordering the common labels. Include the adjoint by exchanging the channel indices and reversing the displacement. The coefficients $K_{sab}$ for each orbit $s$ include those two orientations with their half factors. The orbit average divides them by its size $m_s$, equal to four on axes and diagonals, eight elsewhere. The few remaining two-site terms use direct Fock bounds.

For this spin the expected anticommutator is $\delta_{xy}\delta_{ab}p_a$. Normalize the Gram matrix of the fields by the square roots of their respective $p_a$. Omit zero rows and columns when $p_a=0$, which vanish by positivity. Its finite restrictions satisfy $0\le F\le I$ by the two Gram forms. In particular $\sum_{x\ne0,b}|F_{0a,xb}|^2\le F_{0a,0a}-F_{0a,0a}^2\le1/4$. Cauchy applied jointly to $\sqrt{p_a}F_{0a,xb}$ and $\sqrt{p_b}K_{sab}/m_s$ bounds the full contribution for this spin by
$$
 \tfrac12\sqrt{\max_b\sum_{s,a}|K_{sab}|^2/m_s}.
$$
Sum over spins. [pairs.py](pairs.py) evaluates the roots with outward-rounded integer arithmetic. The resulting two-site costs including errors are below $0.951\cdot10^{-6}$ and $1.163\cdot10^{-6}$ for strips 4 and 5 respectively. [refine.py](refine.py) combines this estimate with all larger groups and the exact constant terms. [Its output](refine.txt) gives the two base caps
$$
 k_{40}\le1.2461710,\qquad k_{50}\le1.2461865.
$$
These are sufficient upper bounds on the residual costs at $t$. As an intermediate check, keeping the extra thermal inequality of [the earlier displacement proof](../h6audit/SHIFT.md) and using a fixed shift $0.00061$, [front.py](front.py) reaches $0.244700$.

## 3. Two temperature-dependent displacements

Write $\delta=t-T$, $0\le\delta\le0.000306$. On the side $\mu_\uparrow-\mu_\downarrow=4$ shift the upper end of strip 3 from $(2.92,-1.08)$ by $(2\delta,2\delta)$ and the upper end of strip 4 from $(3.15,-0.85)$ by $(5\delta,5\delta)$. Reflect those points into the opposite side. This leaves the spin imbalance unchanged. The new left ends of strips 4 and 5 remain strictly before their old right ends.

To enlarge a strip to the right by $r\delta$, first work at its old right end $\mu^0$. With $h$ the signed unit charge of an energy row and $P$ its projected first vector, put $Y=\sum hP^\dagger P$, as in the displacement proof. Let $L$ be the rounded cooling expression of (3) in the base proof. At the new end $\mu^0+r\delta(1,1)$ the expression
$$
 \overline E_t(\mu^0)+\delta(L+rY)
 =
 E(T,\mu^0+r\delta(1,1))+
 \frac{T}{t}[\overline E_t(\mu^0)-E(t,\mu^0)]
$$
has nonnegative expectation in the state at the **actual** fields. Thus a positive-square majorant of $L+rY$ with cost $\gamma_i(r)$ gives the new right cost $k_{i1}+\delta\gamma_i(r)$. For any fraction of the shift interpolate the two algebraic identities for $r=0$ and the full $r$ before invoking the thermal test. The same holds between reflected vertices by spin relabeling as in the base proof. No test on a state at the wrong chemical potentials is required.

[response.py](response.py) rebuilds only the short direct and reverse contractions from the original checked operator list. In the integer units of [extend.py](../h6/extend.py), if $(Y_0,G,R)$ are the first-vector Gram and the two field-independent thermal coefficient matrices at $t$, the two terms of the new slope have numerators
$$
 r t D_* h Y_0-G,\qquad -R,\qquad
 \text{denominator }t\,2^{68}D_*,\quad D_*=1000\cdot 2^{43}.
$$
[transport.py](transport.py) proposes positive corrections by iterating the weight matrix in the paired construction against a large-eigenvalue state of the resulting star. The proposal can use floating point. Acceptance only uses stored signed integer factors, their positive Gram matrices in units $2^{-56}$, the original signed terms above and the exact five-site checker of the base proof. The factors are allowed to differ across the four cases. [joint.py](joint.py) checks
$$
 \gamma_3(2)<0.597,\quad \gamma_4(0)<0.14943,\quad
 \gamma_4(5)<2.460,\quad \gamma_5(0)<0.207.
$$
All other unshifted slopes come from the base table. For a strip shortened at its left end by $r'\delta$ within width $w$, the new left cost is
$$
 k_{i0}+(k_{i1}-k_{i0})r'\delta/w+\delta\gamma_i(0).
$$
Use $(r',w)=(2,0.23),(5,0.30)$ respectively. In particular both terms in the interpolation use the same unshifted slope. All costs along moving vertices are affine in $\delta$. At each $T$ use the old right boundary as an additional knot wherever the strip was enlarged. This covers the entire field band, with all other regions and temperatures above $t$ unchanged.

The limiting inequality at $T_*$ is at the new left end of strip 4, with cost at most $1.246214660312$. The [exact comparisons](joint.txt) certify $16T/(\pi\,\mathrm{cost})>1.00000132$ at the checked lower-strip knots. The fixed high-temperature comparisons and angular estimate are checked with $\lambda=1.0000008$. This proves the stated extension under the analytic reduction.

## Reproduction

First run [the complete base calculation](../h6/README.md) with the pinned source. This supplement also uses Numba (tested with 0.67.0) to fill the integer Fock blocks. Run from this directory with assertions enabled.

~~~console
python -B residual.py
python -B refine.py
python -B front.py
python -B joint.py
~~~

The first command builds the two compressed corner files locally. The last reads [the strip 3 factor](cost3_2.npz), [two](cost4_0.npz) [strip 4 factors](cost4_5.npz) and [the strip 5 factor](cost5_0.npz) with pickle disabled. Rerunning the optional proposal script transport.py replaces these four files and may change their low bits. The stored factors suffice. Run [the independent checks](../h6staraudit/README.md) after generating the corner files. The finite arithmetic does not certify the thermodynamic and angular arguments.
