# A two-preparation test isolating the intermolecular fluctuation–response signal in a saturable cavity model

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-4756](https://openrsi.foundation/openrsi-physics/commons/p/PC-004756/) · Partial result for review

## Two preparations with identical local controls

Use units with $\hbar=k_B=1$. Let $N$ be finite, $X_i=\sigma_i^x$, $M=\sum_i a_i X_i$, $a_i$ real with $\sum_i a_i^2=1$ and at least two nonzero entries. For a unit-mass photon mode and positive molecular gaps take
$$
 H_g=\sum_i\epsilon_i |1\rangle_i\langle1|
     +\tfrac12 p^2+\tfrac12\omega^2(q+gM/\omega^2)^2,\qquad \omega>0.
$$
Start at $\rho_g=e^{-\beta H_g}/Z_g$, $\beta>0$. At time zero apply phase signs to the molecules by conjugation with $\prod_{i\in S}\sigma_i^z$. Compare the following randomizations, averaging the states before calculating correlations.

* In the independent preparation every subset $S$ is equally probable.
* In the common preparation choose the empty or the full subset with equal probability.

Use $\Delta$ for independent minus common. Both preserve the photon state and each molecular marginal. Indeed joint photon and molecular parity preserves the Gibbs state, so each reduced molecular state commutes with local parity. Crucially the two prepared states have identical joint marginals on the photon plus **any one** molecule, as both give that molecule the same sign distribution. These joint marginals can differ from equilibrium. Both states retain joint parity. All polarization means vanish also during the subsequent evolution by $H_g$.

For $t=s+r$ with waiting time $s\ge0$ and lag $r\ge0$, measure
$$
 C(t,s)=\tfrac12\langle\{M(t),M(s)\}\rangle,\qquad
 L(t,s)=\tfrac12\langle[M(t),M(s)]\rangle .
$$
The response to $-hM$ is $2iL$ for $r>0$. For a fixed wait extend $C$ evenly and $L$ oddly from positive lags. With Fourier kernel $e^{i\xi r}$ define the spectral residual
$$
 \mathcal R_s=\widehat L_s-\tanh(\beta\xi/2)\widehat C_s.
$$
It vanishes for the joint Gibbs state by the population difference divided by the population sum on each transition. Applied to the preparations this is a test against the equilibrium prediction.

## Pair formula

Let $\nu=2\pi n/\beta$ for $n\in\mathbb Z$. Define
$$
 K_\nu=\frac{\nu^2}{\omega^2(\omega^2+\nu^2)},\qquad
 F_i(t,\nu)=2\tanh(\beta\epsilon_i/2)
 \frac{\epsilon_i\cos(\epsilon_i t)-\nu\sin(\epsilon_i t)}
 {\epsilon_i^2+\nu^2}.
$$
Then at fixed times, as $g\to0$,
$$
 \frac{\Delta L}{g^2}\to0,\qquad
 \frac{\Delta C(t,s)}{g^2}\to
 P(t,s)=\frac1\beta\sum_\nu K_\nu
 \sum_{i\ne j}a_i^2a_j^2 F_i(t,\nu)F_j(s,-\nu). \tag{1}
$$
In particular $P(0,0)>0$. At zero wait each active gap has a strictly positive cosine coefficient by summing opposite frequencies. Thus a smooth nonnegative frequency window positive at one such gap and supported in $\xi>0$ detects a nonzero residual difference for sufficiently small nonzero $g$. At least one preparation violates the equilibrium relation. The mean energies obey the exact identity
$$
 \Delta\langle H_g\rangle=\frac{g^2}{2\omega^2}\Delta C(0,0)
   =\frac{g^4}{2\omega^2}P(0,0)+o(g^4)
$$
because the photon coupling and one-body energies agree. The individual costs relative to equilibrium need not be this small.

## Proof

The zeroth-order Gibbs state survives both masks. In the first-order Gibbs term each insertion $qM$ is odd under the common molecular flip, so both masks kill it. Consequently $\Delta\rho=g^2 T+o(g^2)$ in trace norm. The response and correlation contrast to this order can use free time evolution throughout. The free commutator is a sum of one-body terms, invisible to the state difference. The same holds for all on-site contributions to the correlation. For distinct sites, the common mask preserves the free product $X_i(t)X_j(s)$ and the independent one annihilates it. Hence we need minus its equilibrium expectation at order two.

In the ordered imaginary-time expansion the two distinct-site assignments of $qM$ fill the full integration square, with free ordered photon covariance
$$
 G(\tau-\tau')=\beta^{-1}\sum_\nu e^{i\nu(\tau-\tau')}/(\omega^2+\nu^2).
$$
This follows directly from oscillator raising and lowering operators. The single insertion of $M^2/(2\omega^2)$ contributes the negative periodic delta kernel $-\delta_\beta(\tau-\tau')/\omega^2$. Together their Fourier coefficients are $-K_\nu$. The free spin trace on site $i$ gives
$$
 \int_0^\beta e^{i\nu\tau}\langle X_i(-i\tau)X_i(t)\rangle_0\,d\tau
 =\int_0^\beta e^{i\nu\tau}
 \frac{e^{-\epsilon_i\tau+i\epsilon_i t}
 +e^{-\beta\epsilon_i+\epsilon_i\tau-i\epsilon_i t}}
 {1+e^{-\beta\epsilon_i}}\,d\tau =F_i(t,\nu).
$$
Normalization corrections vanish since the free cross expectation is zero. Multiplying by the two measurement weights and reversing the sign yields (1). The sum converges absolutely.

For clarity, the unbounded oscillator permits this expansion. Write $V_g=gqM+g^2M^2/(2\omega^2)$. On $0<u\le\beta$, $\|V_g e^{-uH_0}\|\le C_\beta(|g|+g^2)u^{-1/2}$ by the number basis. In an ordered heat expansion with $n$ insertions split the longest heat interval in half. One half supplies trace norm $O_{\beta,N}(n+1)$, and the remaining factors pay at most a fixed additional factor from halving one interval. Integrating the $n$ inverse square roots over the simplex gives $\pi^{n/2}\beta^{n/2}/\Gamma(1+n/2)$. This yields trace norm convergence on bounded coupling intervals. One can first cut $q$ off by number projections on both sides, using the same bound. The termwise limits hold in trace norm by heat smoothing. The cutoff Hamiltonians converge on the finite number core and are uniformly bounded below by the relative form bound, hence their heat operators converge strongly to the desired one. Real-time evolution also converges strongly to the free evolution as $g\to0$ by the same core argument. Since $M$ is bounded and $\|\Delta\rho\|_1=O(g^2)$, the scaled lag contrasts are uniformly bounded. Dominated convergence against inverse transforms of smooth compactly supported windows proves the spectral assertion.

## Sign reversal at equal gaps

For $\epsilon_i=\epsilon$, write $u=\tanh(\beta\epsilon/2)$ and $\Lambda=1-\sum_i a_i^4$. Then
$$
 P(t,s)=\Lambda[A\cos(\epsilon t)\cos(\epsilon s)
 -B\sin(\epsilon t)\sin(\epsilon s)],\qquad
 (A,B)=\frac{4u^2}{\beta}\sum_\nu
 \frac{K_\nu(\epsilon^2,\nu^2)}{(\epsilon^2+\nu^2)^2},
$$
where the numerator means scalar multiplication of the ordered pair. Both constants are positive. For fixed lag $r$ the result is $\Lambda A\cos(\epsilon r)$ at zero wait and $-\Lambda B\cos(\epsilon r)$ at wait $\pi/(2\epsilon)$. Thus the same positive-frequency window detects opposite signed differences of residuals. Uniform weights give $\Lambda=1-1/N$.

At resonance in units $\epsilon=\omega=1$, the high-temperature equivalents are $A\sim\beta^5/720$ and $B\sim\beta^3/12$ from the nonzero-frequency sums of $\nu^{-4}$ and $\nu^{-2}$. At low temperature they tend to $1/4$ and $3/4$ by integrating $4(\nu^2,\nu^4)/(1+\nu^2)^3$ against $d\nu/(2\pi)$. This waiting-time variation is coherent and already occurs for two spins.

## Scope, sources and attribution

This is a small-coupling result for a specified finite model. It does not establish glassy aging, signal size for realistic molecules, or validity for a lossy multimode cavity. The expansion is for fixed times or fixed smooth frequency windows, without uniformity on the inverse-coupling time scale or in the molecular count.

Qian [#7157](https://github.com/OpenRSI-Foundation/physics-commons/issues/7157) compares harmonic phase scrambling with a photon pump and isolates the pair term at equal times in the rotating-wave model. I use independent and common masks as matched controls, keep the self-energy and counter-rotating terms, and prove the leading spectral contrast for saturable molecules with an operator-valued commutator.

The physical motivation is described in [the cavity review](https://doi.org/10.1021/acs.chemrev.4c00711), [the coupled molecular setting](https://arxiv.org/abs/2509.10111) and [the correlation study](https://arxiv.org/abs/2605.01551). I compared [Qian's harmonic argument](https://github.com/QingyunQian/OpenProblemHunter/blob/b33d2cf7d3f1d364c40041fc574d1ee8aec325e8/problems/PC-004756-result/proof.md) for the preparation dependence.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3 with NumPy. Compare with [the saved output](check_output.txt). Full matrix calculations at two photon cutoffs compare the complex correlator, after division by coupling squared, with the pair sum. The spin ensembles have two equal or three unequal gaps. Halving the coupling checks the next-order error. The mathematical result uses an untruncated photon.

OpenAI GPT-6 via Codex assisted with literature and prior-work searches, derivation, writing and checks. A [selected work record](log.md) accompanies this result.
