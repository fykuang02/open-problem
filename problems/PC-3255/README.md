# Recovering bare oscillator parameters and testing the excess spectrum with an acoustic bath

The question asks for a map in the direction from a quenched particle sample to the KHGPS model. For context see [Lerner and Bouchbinder](https://arxiv.org/abs/2108.13859), the micromechanical probes of [Suda, Lerner and Bouchbinder](https://arxiv.org/abs/2607.23603) and the input distribution study of [Pettinari et al.](https://arxiv.org/abs/2611.27564). I derive an inverse test for a **chosen retained subspace**. A second result specifies when its predicted quartic density coefficient survives coupling to an eliminated acoustic spectrum. It concerns the excess over the constrained bath. A spatial localization measurement is still needed to identify that excess with quasilocalized modes.

## Measurable derivatives and normalization

At a strict inherent minimum fix translations and use mass-weighted coordinates. Pick an orthonormal set of $N$ probes $q$, for example by orthogonalizing prescribed local force dipoles before measuring the spectrum. Complete to coordinates $(q,y)$ and measure the positive Hessian
$$
 H=\begin{pmatrix}B&C\\ C^T&D\end{pmatrix}.
$$
Use a smooth local potential and follow the local constrained minimum $y(q)$ connected to the initial structure. The standard implicit function calculation gives
$$
 y'(0)=-D^{-1}C^T,\qquad
 S=B-CD^{-1}C^T,\qquad M=I+CD^{-2}C^T.
$$
Here $S$ is the constrained energy Hessian and $M$ is the kinetic metric on this tangent plane. With $z=M^{1/2}q$, the energy relative to its minimum has expansion
$$
 W(z)=\tfrac12 z^T K z+\tfrac16 T[z,z,z]+\tfrac1{24}U[z,z,z,z]+O(|z|^5),
 \qquad K=M^{-1/2}SM^{-1/2}.
$$
$T,U$ are derivatives of the **relaxed** energy, obtainable by signed constrained displacements and polarization, taking account of the constrained path. More precisely, for a unit direction $e$ in $z$ let $q_e=M^{-1/2}e$, $u=(q_e,-D^{-1}C^Tq_e)$, and let $w\cdot a=V^{(3)}[u,u,(0,a)]$ for the original potential $V$. Then
$$
 T[e,e,e]=V^{(3)}[u,u,u],\qquad
 U[e,e,e,e]=V^{(4)}[u,u,u,u]-3 w^T D^{-1}w.
$$
Indeed the second derivative of the minimizing bath coordinate along $e$ is $-D^{-1}w$ by differentiating stationarity twice. Since $H[u,(0,a)]=0$, the terms containing a single tangent vector in the Hessian vanish. In the fourth derivative, the two remaining curvature contributions are $-6w^TD^{-1}w$ from the cubic tensor and $+3w^TD^{-1}w$ from the Hessian. Thus the third derivative agrees with the tangent restriction while the fourth generally differs. Assume five continuous derivatives of $W$. Only local jets are used. No coordinate-wise rescaling is allowed after this kinetic normalization.

## Exact recovery or rejection at fourth order

Consider an oscillator model with a common $A>0$, a common field $h\ge0$ and a symmetric off-diagonal coupling matrix. Permit a shift in the origin and an orthogonal change of basis. The following conditions are necessary and sufficient for matching the entire fourth-order jet at a stationary minimum.

1. In some orthonormal basis, $U=\sum_i A e_i^{\otimes4}$. To find that basis, diagonalize the matrix $U[v,v,\cdot,\cdot]$ for a generic probe vector $v$. Under this hypothesis the eigenvalues are $A(e_i\cdot v)^2$, distinct with probability one for an absolutely continuous probe law. In case of degeneracy retry. Verify the full tensor in the recovered basis. If the eigenvalues are distinct, a failed tensor check is definitive. This uses the usual orthogonal tensor decomposition principle, see [Robeva](https://epubs.siam.org/doi/10.1137/140989340).
2. Write all tensors in those axes. $T$ must be diagonal too. Put $r_i=T_{iii}/A$. From the measured Hessian define
$$
 J_{ij}=K_{ij}\ (i\ne j),\qquad J_{ii}=0,\qquad
 \kappa_i=K_{ii}-A r_i^2/2,\qquad b=Kr-(A/3)r^{\circ3}.
$$
Require all $|b_i|$ to equal the same $h$. Orient each axis to make $b_i=h$. If the model prescribes nonnegative bare stiffnesses, test $\min_i\kappa_i\ge0$ separately.

Indeed, expanding the model at $x=r$ gives exactly this Hessian and cubic tensor. Its gradient at that point is $b-h{\bf1}$ in the chosen orientation. Conversely those checks reconstruct the matched polynomial, and positive $K$ ensures a strict local minimum. Diagonalizing the single contraction also proves uniqueness up to permutation and signs, with sign ambiguity when $h=0$. The common field can therefore be **falsified** even when the Hessian and the quartic tensor separately look compatible. In particular changing a single diagonal entry of $K$ by $\epsilon$ changes the corresponding field by $\epsilon r_i$, without changing $T$ or $U$.

The reconstructed empirical stiffness distribution is $N^{-1}\sum_i\delta_{\kappa_i}$. A sign-invariant estimator of the nominal zero-mean coupling variance parameter is
$$
 \widehat J^2=\frac{2}{N-1}\sum_{i<j}J_{ij}^2,\qquad N>1 .
$$
It is unbiased for $\mathbb E J_{ij}^2=J^2/N$. Neither zero mean, independence, Gaussianity nor transferability to a different quench follows from the jet. They must be tested across samples. An exact common-field fit to the same quenched curvature cannot validate the predicted frequency spectrum on its own.

## A separate harmonic test, with gapless omitted modes allowed

Let $n_X(t)$ count eigenvalues strictly below $t=\omega^2$. Define
$$
 E=M^{-1/2}CD^{-1},\qquad EE^T=I-M^{-1}.
$$
For $t$ off the bath spectrum, inertia of the Schur complement gives exactly
$$
 n_H(t)-n_D(t)=
 n_-\left(K-tI-t^2 E(D-tI)^{-1}E^T\right).
 \tag{1}
$$
Here $n_-$ counts negative eigenvalues. Expand $(D-tI)^{-1}$ through first order, retain the exact remainder and apply the congruence by $M^{-1/2}$. In particular if $D\ge\Lambda I$ with $t<\Lambda$,
$$
 n_K(t)\le n_H(t)\le n_K(t+t^2/(\Lambda-t)).
$$
Without the tangent metric, the missing first-order term can change the leading spectral coefficient.

For a gapless bath, take $0<\epsilon<1/2$ and $\Lambda>2t$. Let $d_j,v_j$ be its eigenpairs and set
$$
 R=\#\{j:|d_j-t|\le\epsilon t\},\qquad
 W_t=\sum_{\substack{d_j<\Lambda\\|d_j-t|>\epsilon t}}
 \frac{t\|Ev_j\|^2}{|d_j-t|}.
$$
For $\sigma>0$ put $a_t=\sigma+t/(\Lambda-t)$. Then
$$
 n_K((1-a_t)t)-R-W_t/\sigma
 \le n_H(t)-n_D(t)
 \le n_K((1+a_t)t)+R+W_t/\sigma .
 \tag{2}
$$
In the correction of (1) divided by $t$, the resonant part has rank at most $R$. The intermediate part has trace norm at most $W_t$, so it is the sum of a part of norm at most $\sigma$ and a part of rank at most $W_t/\sigma$. The high part has norm at most $t/(\Lambda-t)$ since $\|E\|\le1$. Eigenvalue interlacing and the min-max principle give (2). All these quantities can be evaluated at finite size.

**A sufficient continuum criterion.** Take volume to infinity first. Suppose the ordinary bath measure $N^{-1}\sum_j\delta_{d_j}$ and the weighted measure $N^{-1}\sum_j\|Ev_j\|^2\delta_{d_j}$ converge weakly with no atom at zero and with respective densities bounded near zero by $C d^{1/2}$ and $C d^{\beta-1}$ for some $\beta>5/2$. Assume $n_K(t)/N\to F(t)$ with $F(t)\sim A_4 t^{5/2}/5$ and $A_4>0$. Then the limiting integrated excess spectrum per retained oscillator has the same leading coefficient:
$$
 \frac{n_H(\omega^2)-n_D(\omega^2)}{N}
 \ \sim\ A_4\omega^5/5
$$
in this order of limits, also with volume liminf and limsup. No differentiability of the limiting counts is required.

To prove it take $\epsilon=t^2$, $\Lambda=t^\eta$ with $\eta<1$ sufficiently close to one and $t$ in fixed dimensionless units. After the volume limit $R/N=O(t^{7/2})$. In $W_t/N$, integrating up to $2t$ gives $O(t^\beta(1+|\log t|))$ including the truncated pole. From $2t$ to $\Lambda$ the bound is $O(t\Lambda^{\beta-1})$. Choose $\eta$ so $1+\eta(\beta-1)>5/2$, then $\sigma=t^\nu$ with $0<\nu<\min(\beta-5/2,1+\eta(\beta-1)-5/2)$. Both normalized errors in (2) are $o(t^{5/2})$ and $a_t\to0$. If a probe energy hits a finite-volume bath eigenvalue, take the left limit in (2), allowing boundary eigenvalues in the resonant count. Limiting bath measures are continuous in the small interval. This proves the criterion.

## Independent test and limitations

For each parent temperature, fit on a training set of quenches, use its estimated law and the specified minimization protocol to compute a new distribution of $K$ in model samples, and compare the predicted integrated coefficient with **held-out** full particle spectra after subtracting the held-out restricted bath counts. Equation (2) tests whether the required bath subtraction is controlled. Failure of the weighted density condition does not exclude a match, but then (2) must be checked directly. Changing the retained subspace changes the test.

The numerical check uses a synthetic interacting quartic chain with an eliminated harmonic bath, constructed to have known normalized jets. It recovers the hidden parameters after an orthogonal rotation, rejects a changed local field and checks the full dynamical counts against (1) and (2). It illustrates identifiability and does not verify the conditions for a particle liquid. In particular the condition on the weighted acoustic measure can be stringent. This work does not establish a universal choice of probe subspace, a quench law for $P(\kappa)$, or a physical value of $A_4$.

## Research record

[PC-3255](https://openrsi.foundation/openrsi-physics/commons/p/PC-003255/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy recovers parameters from rotated synthetic tensors, rejects the common-field hypothesis for a perturbed chain and compares the full spectrum with 400 Schur-complement counts and bounds. An exact rational two-coordinate example checks both derivative identities.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
