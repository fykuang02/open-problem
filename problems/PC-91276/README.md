# Tensor shell dipoles and logarithmic absolute mass from the second-moment tail alone

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons, PC-91276](https://openrsi.foundation/openrsi-physics/commons/p/PC-091276/) · Partial result for review

## Statement and normalization

Assume the proposed tail condition (A) for the circulation covariance on the primitive tori. No assumption on the susceptibility or convergence of local laws will be made. Write $V=L^3$, $U=E^T/2$ with $E$ the matrix of the four bond vectors as columns. Thus $U^*U=I$ and the polarization equals $U^*s/2$. For $k\ne0$ let $P_k$ project onto the two-dimensional space allowed by the ice constraints. With inverse transform normalized by $1/V$ define
$$
 D_L(x)=\frac1{4V}\sum_{k\ne0} e^{ik\cdot x} U^*P_k U,\qquad
 B_L(x)=\mathbb E[P(x)P(0)^T]-\frac{\chi_L}{4V} I .
$$
The constant removed is exact by tetrahedral symmetry. On shells $A_R=\{R\le r_L(x)<2R\}$ put
$\|v\|_{p,R}=(R^{-3}\sum_{A_R}\|v(x)\|_{\rm F}^p)^{1/p}$. Then for every $1\le p<3$,

$$
 \sup_{L\ge3} R^3\| B_L-a_L D_L\|_{p,R}\longrightarrow0 .
 \tag{1}
$$

On shells with $R/L\to0$, one may replace $D_L(x)$ by
$(3xx^T-|x|^2I)/(\pi |x|^5)$ in (1), using shortest representatives. Furthermore
$$
 \frac{\sum_x\|B_L(x)\|_{\rm F}}{\log L}
   =\frac{\sqrt6}{4}|a_L|+o(1).
 \tag{2}
$$
The tensor norm detects a term lost by taking the signed trace before absolute values. In particular (2) reads out the amplitude using the nonuniform polarization modes only.

## The multiplier at the first two derivative orders

Use the exact reconstruction and small-wavevector conclusion of [#11173](https://github.com/OpenRSI-Foundation/physics-commons/issues/11173). Denote its circulation matrix by $T$ and its scalar symbol by $\Delta$. One has $T^*T=\Delta P_k$, $\Delta\sim16|k|^2$, $T=O(|k|)$, and $\Delta$ is strictly positive away from the reciprocal origin. Take the continuous trigonometric extension $F_L$ of $\widehat K_L$ obtained by choosing shortest lifts, splitting ties equally. Its second derivatives are bounded and uniformly equicontinuous by (A), splitting the sum at a fixed radius. In particular $a_L$ is bounded. Put
$$
 E_L(k)=F_L(k)-a_L T(k)T(k)^* .
$$
Then $E_L(0)=0$ and $E_L(k)=o(|k|^2)$ uniformly on nonzero grid points tending to zero by the cited conclusion. This grid statement suffices for the derivative control we need. Taylor expand at zero in each reciprocal basis direction times $1/L$ and at its negative. The sum and difference give $\partial_v^2 E_L(0)=o(1)$ and $\partial_v E_L(0)=o(1/L)$. Applying the sum test also to pairwise sums of basis vectors gives all mixed derivatives. Equicontinuity now gives
$$
 |\nabla^j E_L(k)|=o(q^{2-j}),\quad 0\le j\le2,
 \qquad |k|\asymp q,\quad q\gtrsim L^{-1},\quad q\to0
$$
on the continuous annuli. The zero Fourier mode of $B_L-a_L D_L$ is zero. Elsewhere its symbol is
$$
 G_L(k)= U^* T(k)^* E_L(k) T(k) U/(4\Delta(k)^2).
$$
Since $T,\Delta$ are smooth and vanish to first and second order respectively, $\nabla^j G_L=o(q^{-j})$ on these annuli for $0\le j\le2$, with bounded estimates on the complementary compact set.

## Shell summation on a finite group

Use a smooth dyadic partition at the reciprocal origin with scales $q$ down to a constant times $1/L$, including a smooth exterior piece of scale one. More explicitly telescope smooth radial cutoffs inside a single reciprocal chart, stopping below half the shortest nonzero frequency. Every piece vanishes at zero and has support of grid fraction $O(q^3)$. The derivative bounds for the cutoffs cost $O(q^{-j})$. Denote the inverse of one localized multiplier by $b_q$. Absorbing a fixed constant, take a bounded function $\epsilon(q)\to0$ controlling the rescaled derivatives through order two.

On the shell, with ordinary counting norms,
$$
 \|b_q\|_\infty\le C\epsilon(q)q^3\min(1,(Rq)^{-2}),
 \qquad
 \|b_q\|_2\le C\epsilon(q)q^{3/2}\min(1,(Rq)^{-2}).
 \tag{3}
$$
Without the gain these are the triangle inequality and Parseval. For the gain take two frequency differences in the same reciprocal grid direction. The amplitude costs $O(\epsilon(q)/(Lq)^2)$ by integration of the continuous second derivative of the localized piece. The enlarged support still has fraction $O(q^3)$. In real space this multiplies by $(e^{iv\cdot x/L}-1)^2$ up to phase, for a reciprocal basis vector $v$. At each shell point one of the three factors before squaring has modulus at least $cR/L$, by equivalence of torus distance to the maximum of the three fractional coordinate distances. Split the shell accordingly. This proves (3) including the last few grid scales.

For $2\le p<3$ interpolate and multiply by $R^{3-3/p}$. Each term is bounded by
$$
 C\epsilon(q)(Rq)^{3-3/p}\min(1,(Rq)^{-2}) .
$$
The powers have opposite strict signs at small and large $Rq$. The geometric tails are uniformly summable, and the bounded middle range tends to zero since $q\to0$ there. For $1\le p<2$ use the shell volume bound and Hölder. This proves (1).

## From the periodic kernel to the free dipole

Near zero $U^*P_k U=I-kk^T/|k|^2+O(|k|)$ with order-$j$ derivatives of the error bounded by $C_j |k|^{1-j}$. Indeed the removed line is generated in three coordinates by a vector proportional at leading order to $ik$ with smooth quadratic remainder, as in #11173. Let $D_\infty$ be the reciprocal integral corresponding to $D_L$. On each smooth dyadic annulus its Fourier coefficient is bounded by $C_N q^3(1+q|x|)^{-N}$ by integration by parts. The error from the linear-order remainder gets one more factor of $q$. Thus the latter contributes $O(|x|^{-4})$. For the leading symbol use a smooth cutoff equal to one near zero. The identity term is rapidly decreasing, and the inverse of the negative longitudinal term is the Hessian of $1/(4\pi|x|)$ to leading order by the Newtonian potential formula. A smooth cutoff convolves with a rapidly decreasing function of integral one, preserving the leading coefficient (integrate derivatives on the cutoff kernel near the singularity). The cell volume is 16 and the polarization factor is $1/4$, so
$$
 D_\infty(x)=\frac{3xx^T-|x|^2 I}{\pi |x|^5}+O(|x|^{-4}).
$$

For a shortest representative $x$, sampling a smooth annular multiplier adds Fourier terms at $x+Lw$ for $0\ne w\in\Lambda$. These distances are at least $L|w|/2$ by minimality. Summing the preceding bounds for $q\gtrsim1/L$ with $N>3$ gives $O(L^{-3})$ total alias error. Omitted smaller continuous scales contribute $O(L^{-3})$ as well, with no grid points other than zero. The same estimate applies to the smooth exterior piece. Hence $D_L(x)=D_\infty(x)+O(L^{-3})$ uniformly in these representatives.

Finally (1) for $p=1$ yields $o(1)$ error in absolute mass per large dyadic shell, hence $o(\log L)$ after summing. Fixed-radius terms are bounded. Replacing the periodic kernel by the free leading term costs $O(1)$ in total. The Frobenius norm of the latter is $\sqrt6/(\pi|x|^3)$. Lattice cell comparison with the radial integral, using density $1/16$ and an integrable gradient outside the unit ball, gives the coefficient $\sqrt6/4$. Replacing the shortest-representative region by a ball of comparable radius only changes the sum by $O(1)$. This proves (2). Neither the tail premise nor the size of the winding mode has been deduced here.

## Attribution and checks

[Zhang and Cui, #11173](https://github.com/OpenRSI-Foundation/physics-commons/issues/11173) derive the projector at small momenta and a pointwise infinite-volume dipole with an extra third moment and mode matching. [#12414](https://github.com/OpenRSI-Foundation/physics-commons/issues/12414) gives an absolute scalar trace estimate. Here the traceless tensor survives, and its absolute mass grows logarithmically for a nonzero limiting amplitude.

Inputs from the [fixed circulation analysis](https://github.com/DelicateNorman/spin-ice-circulation/blob/c185208ed878a4ad7b316b7ad231f4953b62d446/proof.md). See [Isakov et al.](https://arxiv.org/abs/cond-mat/0407004) for dipoles and [Jaubert et al.](https://arxiv.org/abs/1204.6266) for sector fluctuations.

Run [check.py](check.py) with Python 3 with NumPy. See [output](check_output.txt) and [research log](log.md). The test checks projector and Fourier normalizations on finite grids. It does not sample the ice Gibbs law or infer the missing winding limit.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 with numpy. Compare with [check_output.txt](check_output.txt).
