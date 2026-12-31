# Linear energy barrier between opposite quarter-flux ground states

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91370](https://openrsi.foundation/openrsi-physics/commons/p/PC-091370/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

The equilibrium question [#13439](https://github.com/OpenRSI-Foundation/physics-commons/issues/13439) has affirmative results in [#14574](https://github.com/OpenRSI-Foundation/physics-commons/issues/14574) and [#14626](https://github.com/OpenRSI-Foundation/physics-commons/issues/14626). Consider instead the minimum over continuous paths of link phases joining the minimizing uniform positive and negative fields of the **maximum excess in the instantaneous quarter-filled ground energy**. For $L=4n\ge16$ this barrier satisfies
$$
 2\gamma_n L^2/(L+2)\le \mathcal B_L\le 2L.
$$
Here $\gamma_n$ equals $0.000100,0.000930,0.001070$ for $n=4,5,\ge6$ respectively. We allow twists to change. The lower bound uses [Theorem 1 of #14626](https://github.com/gitchw/physics-commons-contributions/blob/07657da88e0ad7bb8d6db50d14c08fdb35d4640a/pc91370/proof.md) as given, including its extension to all $n\ge4$.

### Macroscopic chirality costs a line of defects

For a plaquette product $z_f$ let $s_f=\Im z_f$. Write $V=L^2$ and $E_*$ for the minimum. The cited estimate states
$$
 E-E_*\ge \gamma_n D,\qquad
 D=\sum_f(1-s_f^2)+\tfrac12\sum_{f\sim g}(1+\Re(z_f z_g))
$$
with unordered dual edges. Since $2(1+\Re(z_fz_g))=|z_f+\overline z_g|^2\ge(s_f-s_g)^2$, distributing the site term over the four incident edges gives
$$
 D\ge\tfrac12\sum_{f\sim g}(1-s_fs_g)\ge\tfrac12\sum_{f\sim g}|s_f-s_g|.
$$
The latter inequality follows by squaring, using $(1-s_f^2)(1-s_g^2)\ge0$.

Let $m=V^{-1}\sum_f s_f$. For each translation use a shortest coordinate path then sum over all starting faces. Averaging translations charges every edge in each direction $L/4$ times on average, since that is the mean cyclic distance. Jensen gives
$$
 V(1-|m|)-D\le\sum_f|s_f-m|
 \le (L/4)\sum_{f\sim g}|s_f-s_g|\le LD/2 .
$$
Here $\sum|s_f|\ge\sum s_f^2$. Every connecting path has $m=0$ somewhere, proving the lower bound. The inequality also gives quantitative polarization of fields with sublinear excess energy.

### Sweeping two cuts

Use a gauge with horizontal bonds proportional to $\exp(-i\pi y/2)$, inserting an extra real sign $(-1)^{n+1}$ across the horizontal wrap. Vertical links are one apart from the same sign on the vertical wrap. This has the minimizing cycle products of #14626. Its conjugate has the same vertical bonds. Other gauges at the two ends can be reached at constant energy by continuous site phases.

Treat the $L$ sets of horizontal edges between consecutive columns in cyclic order. Continuously change each set into its conjugate, one set at a time. At every stage cut the active set and the seam between the last and first columns, i.e. the set with index $L-1$ if sets start at zero. When these coincide take also any other cut. The two strips then have only original or only conjugated bonds internally. Conjugation preserves the spectrum on each strip. The cut operator thus has the same spectrum as the original with the same cuts.

By the minimum trace over rank-$V/4$ projections, deleting a single edge increases that sum by at most one, since the deleted Hermitian bond has eigenvalues $1,-1$ off its kernel. The cut energy is therefore at most $E_*+2L$. An energy-minimizing cut projection can be chosen block diagonal, even at ties. Restoring arbitrary cross-strip bonds contributes zero in that projection. Hence the uncut energy on the path is bounded above by the same number.

This estimates a static minimax energy, without specifying a dynamical switching rate or a limiting interface tension.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
