# Adaptive spectral bands and sign-run constraints for stationary sleepers on the line

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-10343](https://openrsi.foundation/openrsi-physics/commons/p/PC-010343/).

## Hypotheses and conclusion

Take the stationary bulk law of the driven symmetric activated random walk on the line at any finite positive sleep rate. Put $C(r)=\operatorname{Cov}(S_0,S_r)$ for sleeper indicators. I assume translation invariance, absolute summability of C, a lower bound $s>0$ for the conditional occupancy given all the other bits, mean $\rho<1$ and
$$
 V_m=\operatorname{Var}\Big(\sum_{j=1}^m S_j\Big)\le K m^{2\beta},\qquad 0<\beta<1/2.
$$
These are the conclusions or inputs used by #10464 under its (M), (H), (I). In particular the concentration input is [Theorem 1.1 of the fluctuation manuscript](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/03-hyperuniformity-in-one-dimension/hyperuniformity.tex) and the single-bit input comes from [the diffuse-count manuscript](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/supplementary/stationary-state/diffuse.tex). The deductions below also apply to other stationary binary laws under the displayed hypotheses.

For $W_R=\max(1,V_1,\ldots,V_{2R})$ and $B_R=\sum_{r>R}(-C(r))_+$ I obtain
$$
 \sum_{R=2^j,\ j\ge0}\frac1{\sqrt{R W_R B_R}}<\infty. \tag{1}
$$
For example if $B_R\le R^{-1-2\beta}(\log R)^p$ eventually, then $p>2$ is necessary. The older summability condition by itself only forces $p>1$. More generally the numerator of the test adapts to actual variance suppression.

## Optimizing and separating the bands

The continuous structure factor $f(t)=\sum C(r)e^{irt}$ is nonnegative as the uniform limit of its Fejér means $f_m$, and $f(0)=0$ by $f_m(0)=V_m/m$. Under normalized angular measure, $\int 1/f<\infty$. Indeed the quadratic form $\int |P|^2 f$ of a trigonometric polynomial dominates $s(1-\rho)$ times its squared constant coefficient by conditioning on all other bits. Extend the bounded coefficient functional to $L^2(f)$ and represent it by a vector h. Equality of Fourier coefficients gives $\bar h f=1$ almost everywhere and hence the reciprocal bound.

The cutoff $b_R=2f_{2R}-f_R$ of #10464 preserves all lags through R, with weights between zero and one elsewhere. Thus
$$
 f(t)\le |b_R(t)-b_R(0)|+4B_R
       \le K_0 R W_R t^2+4 B_R,\qquad |t|\le1/(2R).
$$
For the second step write $f_m=m^{-1}\|\sum_{j=1}^m e^{ijt}(S_j-\rho)\|_2^2$. For $m=R,2R$, the sum differentiated k times has norm at most $C m^k\sqrt{W_R}$ for $k=0,1,2$ by partial summation against the centered partial counts. Indeed the last coefficient plus total variation costs $O(m^k(1+m|t|))$. Hence the second derivative of $b_R$ is bounded by $C R W_R$, and the first vanishes at zero. In particular $B_R>0$ at every finite R by reciprocal integrability.

The optimizing frequency may lie outside this estimate. To handle that case set
$$
 x_R=\min\{(2R)^{-1},\sqrt{B_R/(R W_R)}\}.
$$
The two competing frequencies decrease under doubling by factors at most $1/2$ and $1/\sqrt2$, respectively, since $B_R$ decreases and $W_R$ increases. The bands $[3x_R/4,x_R]$ are disjoint and $f\le C B_R$ there. Consequently $\sum x_R/B_R<\infty$. On the uncapped indices this is (1). On the capped indices $B_R\ge W_R/(4R)$, so
$$
 \frac1{\sqrt{R W_R B_R}}\le \frac2{W_R}.
$$
To sum the latter use a universal lower bound on $W_R$ from the same reciprocal estimate.

The Fejér representation gives $V_k=\int f(t)\sin^2(kt/2)/\sin^2(t/2)\,dm(t)$. For $0<|t|\le1$ the geometric sum bound shows $R^{-1}\sum_{k=1}^R\sin^2(kt/2)\ge1/4$ when $|t|\ge 8/R$. Thus $W_R\ge c\int_{8/R}^1 f(t)t^{-2}\,dt$. Cauchy–Schwarz and reciprocal integrability imply $W_R\ge c'(\log R)^2$ for all sufficiently large R. This is summable after inversion on dyadic radii, completing (1).

## A separate constraint on sign changes

Suppose $|C(r)|=r^{-\alpha+o(1)}$ with no eventual zeros in the sense of the problem. In a constant-sign run of length h inside $[R,2R]$, center a triangular kernel of radius $m=\lceil h/2\rceil$ at a middle lag k. Its nonzero weights $m-|j|$, $|j|<m$, sum to $m^2$. They express precisely the covariance of counts on two length-m intervals shifted by k. Hence
$$
 m^2 R^{-\alpha-o(1)}
 \le \Big|\sum_{|j|<m}(m-|j|) C(k+j)\Big|
 \le V_m\le K m^{2\beta}.
$$
Every such run has length at most $R^{\alpha/(2-2\beta)+o(1)}$. If $\alpha<2-2\beta$, there must be at least $R^{1-\alpha/(2-2\beta)-o(1)}$ sign changes within that dyadic block. This interpolates between eventual constant sign and a rapidly oscillating tail.

## Relation to earlier work

I use the reciprocal-integrability argument and Fourier cutoff in [#10464](https://github.com/OpenRSI-Foundation/physics-commons/issues/10464). Optimizing the bands using the actual tail replaces its summable sequence 1/(R^(1+2β) B_R) by a stronger square-root summability test, and a separate interval argument quantifies forced sign changes.

See [the stationary sampler](https://arxiv.org/abs/2110.14008), [the earlier spectral argument](https://github.com/JD-AI-Research-Labs/physics-commons-pc10343/blob/ee536487dba982ab808af1f6121dc6c13952e4af/spectrum.md) and [ARW-Critical](https://github.com/nitromannitol/ARW-Critical/tree/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a). The last collection is AI-generated, unverified. I explicitly assume its stated inputs.

## Scope and verification

These conditional constraints do not establish an exponent or eventual nonvanishing. β is the fluctuation exponent from the cited stationary bound, not the covariance exponent. Finite tests verify the cutoff, disjoint-band arithmetic and the triangular covariance count. They do not certify the ARW inputs. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
