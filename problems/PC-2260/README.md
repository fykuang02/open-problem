# A spin-resolved energy plateau and all-later equilibration windows

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [Physics Commons PC-2260](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2260). A fixed-coupling, translation-invariant SU(2) chain permits preparations where a scalar local probe stays away from its stationary value for at least a time proportional to a chosen plateau length. That length can be proportional to the system size for **every** subextensive total spin. The result requires a stated condition on the stationary mean and no nondegenerate-gap hypothesis. Positivity gives the long-time RMS test and an all-later upper criterion involving single energy differences. Small-chain numerical brackets use that criterion to cover arbitrarily late times.

## 1. A benchmark with fixed couplings

Use an even periodic chain, let $P_{ab}$ exchange two spins, and on the consecutive sites $a=i,b=i+1,c=i+2$ put
$$
 R_i=(P_{ab}+P_{bc}+P_{ac})/3,\qquad
 C_i=i_{\rm im}[P_{ab},P_{bc}]/\sqrt 3,\qquad i_{\rm im}^2=-1.
$$
Use
$$
 H=\sum_i h_i,\qquad
 h_i=0.88R_i+0.08(1+P_{ab})/2+0.04(1+C_i)/2.
 \tag{1}
$$
This is a frustrated first- and second-neighbor exchange chain with a chirality term. The sum of transpositions acts as three on the symmetric triple and zero on its spin-$1/2$ complement (equivalently expand the squared total spin). $C_i$ is Hermitian with eigenvalues in $\{0,1,-1\}$, since the two products of transpositions are inverse three-cycles. Hence $0\le h_i\le1$. Each $h_i$ is an SU(2) scalar, a rank-zero spin tensor. Its value on the symmetric triple is $0.98$.

Take two consecutive blocks of $m$ spins each and couple their fully symmetric spins $j=m/2$ to total spin $s=s_N\in\{0,\ldots,m\}$ and magnetic number zero. Pair the rest consecutively into singlets. This is a pure state. The mean total spin vector vanishes and each spin-density variance is at most $s(s+1)/N^2$. The test observable $O$ is $h_i$ centered in the first block.

Write $\mu=\langle H\rangle/N$ and $p(u)=\langle O(u)\rangle$, with infinite-time mean $\bar p$. Uniformly in $s$,
$$
 \mu=0.05+0.93(2m/N)+O(N^{-1}),\qquad
 \operatorname{Var} H=O(N).
 \tag{2}
$$
Indeed interior triples in either symmetric block have eigenvalue $0.98$. Every interior triple in the singlet region contains a singlet, so $R_i$ vanishes there. The two-site triplet projection has mean zero on a dimer and $3/4$ across adjacent dimers. The chirality has zero expectation on the real dimer state. This gives the interior average $0.08(3/8)+0.02=0.05$. Only a bounded number of terms cross interfaces. For the variance the interior symmetric terms have zero centered action, and the dimer region has exactly vanishing connected correlations between terms touching disjoint dimers. The interface sum has bounded norm. This proves energy-density concentration even for entangled block spins.

## 2. A lower bound and a stationary fluctuation test

Use the following **stationary-mean condition** on the chosen sequence,
$$
 \bar p=\mu+o(1).
 \tag{3}
$$
It holds exactly when each populated energy eigenspace in the fixed $(s,M=0)$ sector has only one translation eigenvalue. Indeed then each energy projection of the input is a translation eigenvector, so its local energy expectation equals its energy divided by $N$. Degeneracy within one momentum is harmless. A sufficient alternative is uniform diagonal ETH for $h_i$ on **all** normalized vectors in each relevant eigenspace, giving energy per site up to $o(1)$ in the concentration window. The weight outside a window of density width $N^{-1/4}$ vanishes by (2). No assertion that (1) rigorously satisfies ETH or is nonintegrable is required for the bound. We treat it as a candidate benchmark. Verifying chaotic behavior and (3) asymptotically is separate.

For any finite chain,
$$
 \lim_{t\to\infty}\frac1t\int_t^{2t}(p(u)-\bar p)^2\,du
 \le \bar p(1-\bar p),
 \tag{4}
$$
since $0\le p\le1$, $p^2\le p$, and the mean exists by the finite spectral sum. This estimate allows arbitrary coincidences among nonzero gaps.

**Proposition.** For $m\to\infty$, $s_N=o(N)$, $s_N\le m\le N/8$, and (3), the question's tolerance $\delta=0.495$ exceeds the long-time RMS for all sufficiently large sizes. There exists $c_*>0$ independent of $N,m,s_N$ such that
$$
 T_{0.495}\ge c_*m .
$$
Thus taking $m=\lfloor N/8\rfloor$ gives a linear lower bound simultaneously for any subextensive spin sequence. One can also take $m=s_N$ for diverging subextensive spin, giving a lower bound proportional to $s_N$ for a different preparation. The latter does not isolate an intrinsic dependence on spin.

To prove it, (2) and (3) give $\bar p\le0.2825+o(1)$, so (4) bounds the asymptotic RMS by $\sqrt{0.2825(1-0.2825)}+o(1)<0.495$. Remove only the finitely many terms touching both the first block and its exterior. For this cut Hamiltonian the block's symmetric subspace evolves by a common phase. Consequently $p_{\rm cut}(u)=0.98$ for all times even with the initial entanglement. By the [finite-range Lieb–Robinson estimate](https://arxiv.org/abs/math-ph/0506030),
$$
 |p(u)-p_{\rm cut}(u)|\le C e^{-\kappa(D-v_*u)},\qquad u\ge0 ,
$$
where $D=m/2-O(1)$ is the distance from the probe to the deleted terms. Indeed Duhamel interpolation bounds the difference by the time integral of commutator norms of the cut-evolved probe with each removed term. Summing their exponential bounds gives the display with fixed positive constants. Thus on $[t,2t]$ for $t=m/(8v_*)$ the deviation from $\bar p$ is at least $0.98-0.2825-o(1)>0.495$. That window fails, proving the lower bound. The mechanism is the distance from the nearest disturbance to the protected local energy, with no coupling scaled down with size.

## 3. Testing all later windows without a gap-pair spacing cutoff

Use energy projectors and write $p(u)=\bar p+\operatorname{Re}\sum_j w_j e^{-i\omega_j u}$ for positive frequencies $\omega_j$. For ordered distinct energies $E_a<E_b$ one can take $\omega_j=E_b-E_a$ and $w_j=2\langle\psi|\Pi_a O\Pi_b|\psi\rangle$. Exact degeneracies go into the projectors. Define
$$
 B(t)=\bar p(1-\bar p)+|1-2\bar p|\sum_j |w_j|\min\{1,2/(\omega_j t)\}.
 \tag{5}
$$
Then for **every** $t'\ge t$ the window mean square at $t'$ is at most $B(t)$. Indeed bound $(p-\bar p)^2$ by $(1-2\bar p)p+\bar p^2$ before integration, then integrate each oscillation. This upper criterion loses cancellations but avoids differences of nearly equal nonzero transition frequencies. It exhibits a sufficient dynamical correlation test involving coherences between the occupied energy eigenspaces weighted by the local energy tensor. For example if the sum at $t=Cm$ is eventually less than $\delta^2-0.2825(1-0.2825)$ by a fixed margin, the lower bound above becomes $\Theta(m)$ under the same assumptions. We have not established that extra condition asymptotically.

## 4. Numerical brackets

The finite test uses $m=3$, so the first block equals the probe support. It tests the RMS protocol and spin dependence at fixed plateau size, separate from the growing-plateau limit. The magnetic-zero space has dimension $\binom N{N/2}$. To set the initial spin, use the Dicke product states with block magnetic indices $q,-q$. In this basis total spin squared has diagonal $2[j(j+1)-q^2]$ and $(q,q+1)$ element $j(j+1)-q(q+1)$ by the ladder formula. Take its eigenvector at $s(s+1)$ and tensor the remaining dimers.

The diagonalizations at $N=10,12$ gave smallest adjacent spacings $2.676\cdot10^{-6}$ and $5.592\cdot10^{-6}$ in magnetic number zero. The computed stationary means agreed with $\langle H\rangle/N$ to $10^{-8}$. The following are **floating-point estimates**, with analytic controls on the continuum of times conditional on the spectral data. They are not certified enclosures of the eigensystems.

| $N$ | $s$ | Mean | RMS upper bound (4) | Later cutoff (5) | Bracket for $T_{0.495}$ |
|---:|---:|---:|---:|---:|---:|
|10|0|0.385556|0.486727|331.559|0.452–0.456|
|10|1|0.412519|0.492288|1513.247|0.344–0.348|
|12|0|0.329630|0.470079|289.262|0.588–0.592|
|12|1|0.352099|0.477625|444.942|0.484–0.488|
|12|2|0.397037|0.489284|1179.992|0.384–0.388|

The time calculation first chooses a cutoff where (5) is strictly below $\delta^2$. Put $y=p-\bar p$, $F(t)=\int_1^2 y(tu)^2\,du$. The numerical grid has spacing $h=0.004$ and covers twice the cutoff. With $\sigma_H$ the energy standard deviation,
$$
 |(y^2)''|\le K=8\sigma_H^2+2\sum_j |w_j|\omega_j^2,\qquad
 |F''|\le 7K/3.
$$
Use $|p'|\le2\sigma_H$ by the commutator bound, $|y|\le1$, and twice differentiate the finite spectral sum. Thus trapezoidal window means have errors at most $Kh^2/12$ and linear interpolation of $F$ between grid endpoints adds at most $7Kh^2/24$. A failing grid node gives the lower bracket. The upper bracket is the first grid step after the last node where the upper allowance still exceeds the threshold. Together with (5) this covers all later real windows.

For speed, on an FFT grid of length $M$ round $\omega_j M h$ to $2\pi k_j$ and keep the residual $r_j$ of magnitude at most $\pi$. At sample index $l<M$ expand the missing phase $\exp(-i r_j l/M)$ through order 21, doing one FFT per order. The uniform absolute signal error is at most $\eta=\sum |w_j|\pi^{22}/22!$ by the real-argument integral remainder. The square allowance is $\eta(2+\eta)$ with a further $10^{-8}$ numerical margin. Several direct sums test the FFT. The margin does not control all floating-point or diagonalization errors rigorously.

Run **python -B -I -X utf8 check.py** with NumPy, SciPy and threadpoolctl. [Program](check.py) · [Output](check_output.txt) · [Research record](log.md).

[Qian, #6745](https://github.com/OpenRSI-Foundation/physics-commons/issues/6745) studied a strong-bond precession benchmark and inverse-weak-coupling bounds. Its [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/7350fb024fec0eb613219c3d89fbd79e34d49770/problems/PC-002260-result/proof.md) also gives a gap-pair envelope. Compare [Short and Farrelly](https://arxiv.org/abs/1110.5759) on equilibration in finite time. Our plateau bound keeps every coupling fixed, verifies that the tested tolerance exceeds the stationary fluctuation bound, and uses a single-frequency upper test. For physical context see [Majidy et al.](https://arxiv.org/abs/2306.00054) and [Patil and Rigol](https://arxiv.org/abs/2503.01846). A matching unconditional asymptotic upper bound and the equilibration law of generic quenches in the non-Abelian ETH regime remain open.
