# A matrix test for effective temperature across a distribution of shear-jamming onsets

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-6771](https://openrsi.foundation/openrsi-physics/commons/p/PC-006771/).

## Why averaging by laboratory strain can matter

At a specified imposed strain $\gamma$ take an ensemble of preparations subjected to the same loading and observation window. Let $X$ be a vector of tracer displacement increments with affine motion removed. A small constant force vector $f$ is work-conjugate to $X$. Use the integrated Einstein convention
$$
 C=\operatorname{Cov}(X(0)),\qquad
 R=\partial_f E[X(f)]|_0,\qquad C=2T\,\operatorname{sym} R .
$$
The symmetric part is $(R+R^T)/2$. This equality is precisely the variance-to-response test in every common forcing and readout direction, including the zero-response directions as constraints. In a diffusive window the time factors cancel. Elsewhere this is a test of the finite-window relation only. Throughout, $T$ is in energy units.

Assume each replica has a single local onset $G$, with density $g$ near $\gamma$, and that the force changes the onset to $G-a^T f+o(|f|)$. Positive $a^T f$ advances jamming. The observed branch is $X_-(f)$ or $X_+(f)$ according to whether the shifted onset exceeds $\gamma$ or not. Branch displacement and slope may depend on the realization. For a sufficient regularity hypothesis, condition on auxiliary marks $Z$, with bounded $a=a(Z)$ and uniformly bounded continuous conditional density of $G$ near the cut. Take uniform shift remainder, differentiable branches with bounded slopes, finite second moments, and bounded branch difference continuous in $G$ near the cut conditional on $Z$. A branch denotes an observation under the specified probe protocol, not an assumed equilibrium phase.

Let $p=P(G\le\gamma)$, $0<p<1$, $m=E[X_+(0)|G\le\gamma]-E[X_-(0)|G>\gamma]$. Let $C_b$ be the weighted sum of the two unperturbed conditional covariance matrices and $R_b$ the weighted average response holding each replica's unperturbed label fixed. Then
$$
 C=C_b+p(1-p)mm^T,\qquad
 R=R_b+S,\qquad S=g(\gamma)E[(X_+(0)-X_-(0))a^T\mid G=\gamma] .
$$

The first statement is total covariance. For the second, hold the old label while differentiating the two branches. For each mark the extra signed integral crosses the interval between $\gamma$ and $\gamma+a^Tf+o(|f|)$. Divide by the force amplitude and use continuity and domination. The conditional mean at the cut denotes the density-weighted trace from this integral. It cannot in general be replaced with $m$.

## Test against a branch or configurational temperature

If $C_b=2T_b\operatorname{sym}R_b$, $T_b>0$, then pooling preserves $T_b$ precisely if
$$
 2T_b\operatorname{sym}S=p(1-p)mm^T .
$$
Thus a second nonzero eigenvalue, a negative eigenvalue or a different range of the symmetric switching response rules it out. A quantitative mismatch in at least one unit direction equals the spectral norm of the difference of these two symmetric matrices, by the Rayleigh principle. Without the branch hypothesis add the residual $C_b-2T_b\operatorname{sym}R_b$ to the right-hand side of the test.

Consider constant jump $d\ne0$ and constant shift $a$, with the unperturbed minus-branch baseline independent of $G$, so $m=d$. For positive density the criterion reduces to
$$
 a=\lambda d,\quad \lambda>0,\qquad
 \frac{d}{d\gamma}\log\frac{p}{1-p}=\frac{1}{2T_b\lambda}.
$$
Indeed $S=g\,d a^T$. Testing the mixed bilinear form on $d$ and any vector perpendicular to it first forces parallelism. Matching the remaining coefficient gives the scalar equation. Thus on an interval with constant $T_b,\lambda$ the onset fraction must be logistic there, with strain width parameter $2T_b\lambda$. This is also sufficient. Agreement in one direction alone can conceal a perpendicular shift.

As another consequence let $G=\gamma_0+wU$, where $U$ has median zero and positive continuous density $h$ there. At $\gamma_0$, with fixed $d$ and constant $\lambda>0$, a probe $v$ with $v^Td\ne0$ has

$$
 T_{\rm pool}(v)=
 \frac{v^TC_bv+(v^Td)^2/4}{2v^TR_bv+2\lambda h(0)(v^Td)^2/w}.
$$

For bounded branch data this is of order $w$ as $w\downarrow0$. In an orthogonal direction with positive branch response the ratio still equals $T_b$. Take the weak-force limit **before** narrowing the distribution. The conclusion changes if the shift or jump vanishes with size.

## Measurement protocol

At successive matched strains estimate $p,m,C_b$ on unforced replicas. On paired perturbations with both force signs record which replicas switch labels. Estimate $R_b$ by differencing nonswitchers at fixed unforced labels and extrapolating to zero force. Under the bounded slopes above, excluding the vanishing fraction of switchers does not change that limit. The full slope minus this estimate gives $S$. Aligning each trace to its own onset is a different protocol, since it also moves the observation time. If an independent jammed-state temperature is available, insert that value in the unconditioned residual test as well as testing the jammed branch alone. A volume compactivity by itself has volume units and requires a specified conversion to the tracer energy convention.

## Scope and prior work

This is a conditional finite-window test for a single sharp transition per replica. It requires matched replicas or equivalent conditional statistics. No onset law or numerical temperature is assumed for the experiments. Equality with an Edwards scale still requires a separate measurement and a common energy convention.

[Pan et al.](https://arxiv.org/abs/2306.13416) motivate the onset problem. [Steady weak-probe measurements](https://arxiv.org/abs/cond-mat/0511254), [cyclic compactivity comparisons](https://arxiv.org/abs/2209.10473), [disorder rounding in frictionless cyclic shear](https://arxiv.org/abs/2403.01834) and [Zhao et al. on dynamical heterogeneity](https://scholars.duke.edu/publication/1695820) concern distinct observables or protocols. Here the target is the response of a mixed population at the same imposed strain during loading.

No previous solution for PC-6771 was found in the Physics Commons catalogue or in an open and closed issue search.

## Check

Run `python -B -X utf8 check.py` with the Python 3 standard library. Compare [saved output](check_output.txt). The check differentiates exact two-branch means numerically, compares logistic and Gaussian thresholds, and tests an off-axis probe and narrowing thresholds. It uses no experimental data.
