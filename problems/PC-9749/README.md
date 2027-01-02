# A bound on collective cage fluctuations after removing acoustic compliance

The susceptibility of the distance between clones probes a correlation volume. This study asks which part of its size dependence can survive filtering out acoustic displacements. I give a relative-displacement test that tolerates anharmonic vibrations and disorder, with a finite-size bound on the error in extracting a collective contribution. The test requires an independently controlled intrabasin covariance bound. It leaves open where the test succeeds in a specific soft-sphere glass.

## Observable conditional on one preparation

For each fixed preparation, reduced distance from its jamming point, softness and observation time, draw independent clones with the same protocol. Remove center-of-mass motion and track particles in unwrapped coordinates. Denote their displacements by $u^a$ for clones $a=1,2,\dots$. Choose a connected, bounded-degree, short-range graph once on the reference configuration. Write $B$ for its edge-difference matrix tensored with $I_3$, $D=B^T B$, and $r=3(N-1)$. Use **all** Cartesian components of differences. Define
$$
 X_e^a=(Bu^a)_e,\qquad
 Z_e=\tfrac12(X_e^1-X_e^2)\cdot(X_e^3-X_e^4),\qquad
 K=\operatorname{Cov}(Bu).
$$
The blocks $K_{ef}$ have size $3\times3$. Conditioning on the preparation throughout, independence of the two pairs gives
$$
 E[Z_eZ_f]=\|K_{ef}\|_F^2,\qquad
 S=\frac1r E[(\sum_e Z_e)^2]=\frac1r\operatorname{tr}K^2.
$$
The factor follows from two difference covariances $2K$. This estimator uses only second moments within any one clone. For distance-only data on each edge, twice the dot product in the definition is $|X^1-X^4|^2+|X^2-X^3|^2-|X^1-X^3|^2-|X^2-X^4|^2$. Average the resulting statistics over preparations **after** the clone operation. Dependence between clones or adapting the graph to the measured clones can break the identity.

The usual two-clone susceptibility, e.g. Eq. (4) of [Scalliet, Berthier and Zamponi](https://arxiv.org/pdf/1906.06894), measures fluctuations of squared displacement with a local normalization. The present statistic changes both the displacement field and the clone combination. It tracks collective shifts in relative cage positions. It can miss correlations of purely local widths.

## Error bound without a Gaussian approximation

Suppose the clone law admits a decomposition into subpopulations $s$ with probabilities $w_s$, conditional means $m_s=E[u\mid s]$ and covariance $C_s$. A continuous label works with integrals. Use a physically fixed decomposition when interpreting the result. Set
$$
 A=\sum_s w_s BC_s B^T,\qquad
 H=\operatorname{Cov}_s(Bm_s),\qquad K=A+H.
$$
Assume the intrapopulation vibrational contribution obeys, on the translation-free subspace,
$$
 \bar C=\sum_s w_s C_s\preceq c D^+ .
$$
Here $+$ denotes the pseudoinverse. For example, a Gibbs harmonic well of Hessian $J_s\succeq\mu_s D$ on that subspace gives $C_s=k_BT J_s^{-1}$ and permits $c=\sum_s w_s k_BT/\mu_s$ for positive $\mu_s$. The covariance assumption itself is distribution-free. Near jamming the constants may be large, so one must estimate or bound them independently, including their size dependence. The graph matrix is a comparison operator and need not equal a physical Hessian.

As $BD^+B^T$ is an orthogonal projection of rank $r$, one gets $0\preceq A\preceq c BD^+B^T$. Define $S_H=\operatorname{tr}H^2/r$ and $v=\operatorname{tr}K/r$. Then
$$
 0\le S-S_H=\frac{\operatorname{tr}A^2+2\operatorname{tr}AH}{r}
 \le c\,\frac{\operatorname{tr}A+2\operatorname{tr}H}{r}\le 2cv.
$$
Positivity of the cross trace follows by conjugating $A$ with $H^{1/2}$. In particular for $v>0$, the dimensionless $S/v^2$ differs from $S_H/v^2$ by at most $2c/v$, even if the absolute displacement scale varies. The one-population null gives the sharper $S/v^2\le c/v$.

For any set $W$ of edge pairs, write $S(W)=r^{-1}\sum_{(e,f)\in W}\|K_{ef}\|_F^2$ and define $S_H(W)$ likewise. A spatial version valid on every annulus is
$$
 \left|\sqrt{S(W)}-\sqrt{S_H(W)}\right|
 \le \sqrt{\operatorname{tr}A^2/r}\le c .
$$
This follows by masking the entries in the Frobenius triangle inequality. The global positivity argument need not apply to a mask.

## When growth forces a growing length

Take $W_R$ to contain edge pairs at reference midpoint separation at most $R$, in fixed microscopic units. Suppose each midpoint has at most $b(1+R)^3$ such neighbors counting itself and $\operatorname{tr}K_{ee}\le M$ uniformly. By Cauchy–Schwarz $\|H_{ef}\|_F^2\le\operatorname{tr}H_{ee}\operatorname{tr}H_{ff}\le M^2$. Thus the radius $R_{1/2}$ containing half of the total squared between-population covariance satisfies, for $E_g$ graph edges and $S>2cv$,
$$
 1+R_{1/2}\ \ge\
 \left[\frac{r(S-2cv)}{2 E_g b M^2}\right]^{1/3}.
$$
With bounded $c/v,M/v$ and bounded degree, growth $S/v^2\asymp L^x$, $x>0$, forces at least order $L^{x/3}$ growth of this radius. In the opposite direction a uniform envelope $\|H_{ef}\|_F/v\le C\exp(-d_{ef}/\xi)$ gives $S_H/v^2=O((1+\xi)^3)$ by integrating the neighbor count against $(2/\xi)e^{-2R/\xi}dR$. A bounded length and bounded $c/v$ therefore give a bounded statistic. Bounded susceptibility alone does not prove exponential decay.

## Two indistinguishable powers before filtering

Take a three-dimensional periodic cubic grid with even side $L$, $N=L^3$, unit edge stiffness and $k_BT=1$. A single harmonic population has covariance $D^+$. For the raw four-clone statistic with $B$ replaced by the identity and the same divisor $r$,
$$
 S_{\rm raw}=\frac{3}{r}\sum_{k\ne0}
 \left(4\sum_{\nu=1}^3\sin^2(\pi k_\nu/L)\right)^{-2}=\Theta(L).
$$
Indeed on centered wave indices the eigenvalue is comparable to $|k|^2/L^2$, and $\sum_{k\ne0}|k|^{-4}$ converges in three dimensions. The site variance stays of order one by the same comparison with the first inverse power. For Gaussian clones the variance of their total squared distance is $8\operatorname{tr}[(D^+)^2]$ by diagonalizing the covariance, so the conventional locally normalized susceptibility also grows linearly. Yet $K=BD^+B^T$ gives $S=v=1$ exactly.

Now keep these vibrations and shift the means by a common random sign times $L^{-1/2}(-1)^{i_1+i_2+i_3}$ in one Cartesian direction at site $i$. This two-population model adds one covariance eigenvalue $N/L$ in the staggered mode, whose graph eigenvalue is 12. The raw statistic still grows linearly. After filtering, $H$ has one nonzero eigenvalue $12N/L$ and
$$
 S=1+\frac{24N/L+144(N/L)^2}{r},\qquad v=1+\frac{12N/L}{r}.
$$
Thus the same raw size exponent can coexist with either bounded or diverging filtered susceptibility. The second example also shows that collective scaling by itself cannot establish a full hierarchy.

## Application and scope

At fixed preparation protocol, bin by distance to each sample's zero-temperature jamming density. Repeat the clone test across softness and increasing volume at matched observation conditions. Compare the measured growth with the bound using independently constrained within-cage fluctuations and report how the bound changes with observation time. Failure of uniform compliance control leaves a possible single-well explanation. This is a diagnostic for the question raised by [Scalliet et al.](https://arxiv.org/abs/1706.04112) and the collective vibrations studied by [Berthier et al.](https://arxiv.org/abs/1511.04201). No claim is made about which mechanism controls their data or about a transition line in WCA glasses.

## Research record

[PC-9749](https://openrsi.foundation/openrsi-physics/commons/p/PC-009749/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Summed over all four-clone draws from a finite non-Gaussian distribution, checked the covariance and spatial bounds on a periodic graph, and compared Fourier sums through linear size 64.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
