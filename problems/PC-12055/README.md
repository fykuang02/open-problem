# The bare-charge coefficient need not decay even with a purely multispin perturbation

[PC-12055](https://openrsi.foundation/openrsi-physics/commons/p/PC-012055/). First-order finite-range conservation and the prescribed initial ensemble do not imply pointwise decay of $C(t)$. The example below has isotropic interacting exchange, a uniform longitudinal field and a perturbation containing no one-site term. Its thermodynamic coefficient has a nonzero frequency component, even though it starts at zero and has zero ordinary time average.

## An admissible perturbation

Use spin-half operators $X,Y,Z$ (Pauli matrices divided by two) on periodic rings and then the infinite chain. Put
$$
 M_0=Q_z=\sum_j Z_j,\qquad H_0=\sum_j\mathbf S_j\cdot\mathbf S_{j+1}+\Omega Q_z,\qquad
 B=\sum_j Y_j Z_{j+1},
$$
where $\Omega>0$. Choose any fixed real $\kappa$, for instance $0.37$, and set
$$
 V=i[B,H_0]+\kappa\sum_j Z_j Z_{j+2},
 \qquad M_1=i[B,M_0]=-\sum_j X_j Z_{j+1}.
$$
The Jacobi identity gives $[H_0,M_1]+[V,M_0]=0$. The commutator of $Y_j Z_{j+1}$ with the exchange on that same bond, multiplied by $i$, is $(X_{j+1}-X_j)/4$ and sums to zero. Overlaps with neighboring exchange terms give three-site operators. The field gives $\Omega M_1$. Thus the extensive perturbation is of range three, with no direct uniform transverse drive. The added Ising term is optional and need not be included in the infinitesimal rotation.

The state $\rho_L=e^{h M_0}/\operatorname{Tr}(e^{hM_0})$, $h>0$, is a product ensemble with weights depending only on the allowed eigenvalues. Its mean spin is $m=\frac12\tanh(h/2)$. Translation invariance gives
$$
 C_L(t)=L^{-1}\operatorname{Tr}\rho_L[V,M_1(t)]
$$
for the coefficient in the question, with $M_1(t)$ evolved by $H_0$. The Ising term drops out since it commutes with $\rho_L$.

## Positive measure behind the commutator

In a common eigenbasis use $\omega=E_a-E_b$, $q=M_{0,a}-M_{0,b}$ and weights $p_a$. The operator $M_1$ changes charge only by $\pm1$. The first-order equation gives $\omega(M_1)_{ab}=q V_{ab}$. Define
$$
 \mu_L=\frac1L\sum_{a,b:\ q=\pm1}
   \frac{p_a-p_b}{q}|(M_1)_{ab}|^2\,\delta_{E_a-E_b}.
$$
It is positive and even, and direct substitution yields
$$
 C_L(t)=\int \omega e^{-i\omega t}\,d\mu_L(\omega).
$$
In particular the required $\operatorname{Tr}\rho_L[V,M_1]=0$ holds, with no choice of basis inside degenerate subspaces. The total mass and second moment are bounded independently of $L$. In fact replacing $p_a-p_b$ in absolute value by $p_a+p_b$ bounds them by twice the mean squared norm per site of $M_1$ and of $[H_0,M_1]$, respectively, in the state. Each is a finite sum of translates of local densities with zero expectation, so correlations vanish for disjoint supports in the product ensemble.

A component at $\omega=\Omega$ is unavoidable. Write $Q_x=\sum_j X_j$. Then
$$
 M_1=-mQ_x-\sum_j X_j(Z_{j+1}-m).
$$
The pieces of $Q_x$ of charge $\pm1$ are $Q_\pm/2$ with $Q_\pm=\sum_j(X_j\pm iY_j)$. They have energy differences $\pm\Omega$ exactly, since isotropic exchange preserves total spin. For each sign the centered remainder is orthogonal to the corresponding $Q_\pm$ in both products weighted by $p_a$ and by $p_b$. This follows by tracing the product state: unmatched raising or lowering operators have zero trace, and when the sites match the remaining $Z_{j+1}-m$ is centered. The orthogonality remains valid after restricting the remainder to that frequency since the comparison vector lies entirely there. There is consequently no cancellation of the line in the positive measure. For $Q_+/2$ its mass is
$$
 (4L)^{-1}\langle[Q_+,Q_-]\rangle=m/2,
 \qquad\text{so}\qquad \mu_L(\{\Omega\})\ge m^3/2.
$$

## Order of limits

At each fixed time the infinite-chain commutator sum exists and agrees with the ring limit. This is the usual finite-range Lieb–Robinson estimate: outside a fixed enlarged cone the sum is bounded by an exponentially summable tail, and any fixed finite segment of the sum converges under the local thermodynamic dynamics. Choose a weakly convergent subsequence of $\mu_L$ using the two moment bounds. Its limit $\mu$ is positive, even, and still dominates $(m^3/2)\delta_\Omega$, since this fixed point mass can be subtracted before taking the limit. The moment bounds control the first-moment tail by a constant divided by the cutoff. Thus the actual fixed-time limit satisfies
$$
 C(t)=\int\omega e^{-i\omega t}\,d\mu(\omega).
$$
The same measure works for all $t$. Only now take the long-time average. Dominated convergence gives
$$
 \lim_{T\to\infty}\frac1T\int_0^T e^{i\Omega t} C(t)\,dt
 =\Omega\mu(\{\Omega\})\ \ge\ \Omega m^3/2>0 .
$$
This contradicts pointwise convergence to zero. The unmodulated average is zero because the factor $\omega$ removes any mass at zero. In fact the integral of $C$ over any interval is bounded by twice the total mass of $\mu$.

A sufficient replacement hypothesis in this spectral description is absolute continuity of the nonzero-frequency part of $\mu$, by the Riemann–Lebesgue lemma and first moment bound. More generally absence of nonzero-frequency atoms is necessary for decay. The example isolates the obstruction to the assumptions as stated. It does not decide the zero-field next-nearest-neighbor benchmark or claim a secular change of the bare charge.

## Checks and context

[Output](output.txt) from `python -I -B check.py` with NumPy verifies the operator equation and the frequency weight for small periodic rings. The ring checks are separate from the thermodynamic proof. The perturbative setting comes from [Surace and Motrunich](https://arxiv.org/abs/2302.12804), [weak breaking and nonequilibrium dynamics](https://arxiv.org/abs/2004.11030) and [perturbed Heisenberg chains](https://arxiv.org/abs/cond-mat/0509615). Persistent frequencies from dynamical symmetries and bounds on their response are established ideas, see [the isolated Heisenberg magnet](https://arxiv.org/abs/1905.08266) and [bounds on dynamical response](https://arxiv.org/abs/2003.01035). Here the construction puts a protected line directly in the specified bare-charge **commutator** under its first-order constraint.
