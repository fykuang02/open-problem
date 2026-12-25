# Free-energy density and adjacent-spin partition functions

This note gives an independent analytic route to extending the fixed-spin argument in Jiewen Wang's [Physics Commons #6249](https://github.com/OpenRSI-Foundation/physics-commons/issues/6249), version [a80b5e8](https://github.com/wjw12/hubbard-2d-certificates/tree/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature). The partition-function result below is unconditional. The application in Section 6 uses the accompanying derivations of the analytic reductions and the checked finite identities. The spin enlargement itself does not require new numerical data.

All logarithms are natural. Let $V=L^2$, and let $H$ be the spin-symmetric square-lattice Hubbard Hamiltonian at hopping one and repulsion eight, on an even torus. Let $N=a+b$ be fixed. Write $m=(a-b)/2\ge0$, $m_0=0$ for $N$ even and $m_0=1/2$ for $N$ odd. Write $Z_m$ for the spin-projection trace of $e^{-\beta H}$ at these numbers and $Z_{\mathrm{all}}$ for the sum of such traces over all projections at the same $N$. These functions concern the unperturbed Hamiltonian only.

**Adjacent-spin ratio theorem.** For every compact temperature interval $I\subset(0,\infty)$ and compact density interval $D\subset(0,2)$, along any sequence of allowed sectors with $T\in I$, $N/V\in D$, $V\to\infty$ and $m/V\to0$,

$$
\frac{Z_{m+1}}{Z_m}\longrightarrow 1 .
$$

In particular, for every $\varepsilon>0$ there exist $d>0$ and $V_0<\infty$ such that the ratio is at least $e^{-\varepsilon}$ whenever $V\ge V_0$, $N/V\in D$, $m\le dV$, $T\in I$ and both sectors exist. Otherwise one could take counterexamples with $d=1/j$ and $V_0=j$.

## 1. A coarse comparison

Each spin-$S$ representation of the fixed-$N$ Hilbert space contributes one copy of its multiplicity space to every allowed projection between $-S$ and $S$. Thus $Z_{m+1}\le Z_m$ and $Z_{\rm all}\le (V+1)Z_{m_0}$. We need also a coarse reverse bound. Put $A_{ij}=c^\dagger_{i\uparrow}c_{j\downarrow}$, all ordered site pairs allowed. The sum of $A_{ij}^\dagger A_{ij}$ on the source sector is $(V-a)b$ times the identity. The sum of $A_{ij} A_{ij}^\dagger$ on the target is $(a+1)(V-b+1)$ times the identity. For any source vector $\psi$,

$$
\Big(\sum_{ij}\|[H,A_{ij}]\psi\|^2\Big)^{1/2}
 \le 16\Big(\sum_{ij}\|A_{ij}\psi\|^2\Big)^{1/2}.
$$

The kinetic commutator acts on the pair of labels by a difference of two one-particle hopping matrices, each of norm at most four. The interaction commutator equals $8(n_{i\downarrow}-n_{j\uparrow})A_{ij}$ for $i\ne j$ and vanishes for $i=j$. For a normalized source energy eigenvector, the squared transition amplitudes to all target eigenvectors and all labels give a measure on energy increments $\omega$ with mass $(V-a)b$. Cauchy–Schwarz and the commutator bound give mean increment at most 16. Applying Jensen to $e^{-\beta\omega}$, multiplying by the source Boltzmann weight and summing gives

$$
1\ge \frac{Z_{m+1}}{Z_m}
\ge e^{-16\beta}\frac{(V-a)b}{(a+1)(V-b+1)}. \tag{1}
$$

This alone bounds $Z_{m_0}/Z_m$ uniformly in $V,N$ for each bounded $m$ and $T\in I$, since $b,V-a\ge1$ at each step and both inverse count factors are at most $2m+2$ there. On the sequences of the theorem all four counts stay proportional to $V$, uniformly along the path from $m_0$ to $m$. Hence

$$
0\le\log Z_{\mathrm{all}}-\log Z_m
\le\log(V+1)+O(m)=o(V). \tag{2}
$$

## 2. Recovering a neutral energy–entropy inequality

Take any subsequence with $T\to T_\infty>0$, $\beta_\infty=1/T_\infty$, and local convergence of the canonical states $\rho_m$ to $\omega_0$. Here $\rho_m$ is the normalized density matrix supported on the sector, extended by zero elsewhere. The subsequence exists by compactness of the finite-dimensional local state spaces and a diagonal argument. The states are translation invariant and stationary. By (2), the free energy of $\rho_m$ exceeds the minimum on the space of all states at fixed $N$ by $o(V)$. We use this fact for local maps that preserve $N$ but may change $m$.

Let $B$ be a fixed local operator commuting with $N$, supported on a finite box. Write $\delta B=[H,B]$, which stabilizes in large volumes. For small $h>0$ use the channel on this box with Kraus operators

$$
C_h=\sqrt{1-hB^\dagger B},\qquad \sqrt h B .
$$

Apply it simultaneously to $M_V\ge c_B V$ translates with disjoint supports, separated so that no Hamiltonian term meets two of the boxes. The product channel preserves total number. Ordering the fermion modes by boxes makes the channel a tensor product because its Kraus operators are even. With the same ordering inside each box, the reduced density matrices coincide since translation preserves expectations of even operators, whose parity prefixes cancel, and global parity evenness makes every odd marginal expectation zero. The energy increase of the simultaneous operation equals $M_V$ times that of one operation by locality and translation invariance.

The entropy increase is at least the sum of the separate increases of the reduced entropies on the boxes. Indeed the difference between the sum of the marginal entropies, including the complement, and the total entropy is the relative entropy to the product of those marginals. This decreases under the product channel by [Watrous, Theorem 5.35](https://cs.uwaterloo.ca/~watrous/TQI/TQI.5.pdf#page=31). Divide the free-energy comparison by $M_V$ and take the thermodynamic subsequence at fixed $h$. With $\sigma$ the limiting reduced density matrix and $\Phi_h$ the single-box channel this gives

$$
\omega_0\!\left(C_h H C_h+hB^\dagger H B-H\right)
\ \ge\ T_\infty\left[S(\Phi_h\sigma)-S(\sigma)\right].
$$

The operator on the left is local because all terms of $H$ disjoint from $B$ cancel. Its derivative at zero is $\operatorname{Re}\omega_0(B^\dagger\delta B)=\omega_0(B^\dagger\delta B)$ by stationarity. For $\sigma$ with eigenvalues $r_j$, the entropy right derivative is

$$
\sum_{i,j}r_j |B_{ij}|^2\log(r_j/r_i).
$$

Terms with $r_j=0$ vanish. If a transition from positive $r_j$ to a zero $r_i$ has nonzero amplitude, the derivative is $+\infty$, impossible by the inequality. Indeed the first-order perturbation on the kernel is the compression of $B\sigma B^\dagger$, so a nonzero trace there produces a positive $h\log(1/h)$ term. If that compression vanishes, the kernel contributes no first-order term, and ordinary differentiation on the support gives the displayed formula. Applying $\log t\ge 1+x-e^x/t$ yields, for every real $x$,

$$
\beta_\infty\,\omega_0(B^\dagger\delta B)
\ge (1+x)\omega_0(B^\dagger B)-e^x\omega_0(BB^\dagger). \tag{3}
$$

No infinite-volume equivalence-of-ensembles theorem has been used.

## 3. Local detailed balance

Fix a neutral local $A$ increasing $m$ by one. In a common energy and spin-projection basis write $p_j=(\rho_m)_{jj}$, $u_{ij}=E_i-E_j$ and define the two positive measures

$$
\mu_V=\sum_{i,j}p_j|A_{ij}|^2\delta_{u_{ij}},\qquad
\nu_V=\sum_{i,j}p_i|A_{ij}|^2\delta_{u_{ij}} .
$$

All states at fixed $N$ enter the sums, with zero weights off the chosen sector. In particular $\nu_V$ comes from transitions **into** $m$, whereas $\mu_V$ comes from transitions **out of** $m$. Their masses tend to $\omega_0(A^\dagger A)$ and $\omega_0(AA^\dagger)$ respectively.

Both measures have uniform exponential moments for some positive exponential rate. Each commutation with $H$ adds at most one site in an expansion by connected sequences of local terms. Starting with $s$ sites, at step $j+1$ at most $C(s+j)$ terms contribute for each previous sequence, with bounded commutator norms relative to the preceding term. Thus $\|\delta^k A\|\le C_A^{k+1}k!$, uniformly in $V$. The $2k$-th moments of either measure are bounded by $\|\delta^k A\|^2$. Expanding $\cosh(tu)$ for $t$ small proves the claim.

Take weak limits $\mu,\nu$ along a further subsequence. All fixed moments converge. Apply (3) with $B=p(\delta)A$ and with $B^\dagger$ for any polynomial $p$. Both are neutral and local. This gives

$$
\begin{aligned}
\int |p(u)|^2\big[(\beta_\infty u-1-x)d\mu+e^x d\nu\big]&\ge0,\\
\int |p(u)|^2\big[(-\beta_\infty u-1-x)d\nu+e^x d\mu\big]&\ge0 .
\end{aligned}
$$

Polynomials are dense in $L^2((1+|u|)(\mu+\nu))$. For an orthogonal vector the Fourier transform of that vector times the measure is analytic in a strip by Cauchy–Schwarz and the exponential moment. All derivatives at the origin vanish. Uniqueness of Fourier transforms gives the zero vector. Thus indicators can replace $p$ by approximation. With densities relative to $\mu+\nu$, the two inequalities hold pointwise almost everywhere for every rational $x$, hence simultaneously for all real $x$. In the two lines take $x=\beta_\infty u$ and $x=-\beta_\infty u$ respectively, giving $d\nu=e^{-\beta_\infty u}d\mu$.

At finite volume we instead have the exact identity

$$
\frac{Z_{m+1}}{Z_m}\operatorname{Tr}(\rho_{m+1}AA^\dagger)
=\int e^{-\beta u}d\mu_V .
$$

For any fixed $A$, taking the lower limit along the local subsequence, using compactly supported nonnegative cutoffs first, gives

$$
\liminf_V\frac{Z_{m+1}}{Z_m}\operatorname{Tr}(\rho_{m+1}AA^\dagger)
\ \ge\ \omega_0(AA^\dagger). \tag{4}
$$

To justify the lower limit one may start with a subsequence realizing it and then take the weak limits above. This step needs no exponential-moment estimate at the full physical $\beta$.

## 4. A local projection of mass approaching one

For a fixed box $\Lambda$ of side $\ell$, let $P_\Lambda$ project onto the configurations having an up electron and a vacant down mode, possibly at different sites. Each occupied basis vector in this projection is the target of a box matrix unit increasing $m$ by one and preserving total number. Choose one source per target, allowing the same source more than once. The resulting finite list $A_j$ satisfies $\sum_j A_j A_j^\dagger=P_\Lambda$. Thus (4) implies $\liminf Z_{m+1}/Z_m\ge\omega_0(P_\Lambda)$.

We verify $\omega_0(P_\Lambda)\to1$ without assumptions on phase coexistence or clustering. Put $n=|\Lambda|$, $D_\Lambda=\sum_{i\in\Lambda}n_{i\uparrow}$ and $g=(1-D_\Lambda/(\alpha n))_+$ for $0<\alpha<1/2$. For $i\in\Lambda$ and $j\notin\Lambda$ let $B_{ij}=c^\dagger_{i\uparrow}c_{j\uparrow}g$. These preserve both counts. Only hopping terms crossing the boundary contribute to $[H,g]$, since each such hop changes $D_\Lambda$ by one. Thus $\|[H,g]\|\le C/(\alpha\ell)$ and $\|[H,B_{ij}]\|\le C(1+1/(\alpha\ell))$. Apply the scalar Gibbs inequality in the finite sector and average over $i,j$. For the averages $p=\operatorname{avg}\langle B_{ij}^\dagger B_{ij}\rangle$ and $q=\operatorname{avg}\langle B_{ij}B_{ij}^\dagger\rangle$ this gives

$$
(1+x)p\le C_I(1+1/(\alpha\ell))+e^x q .
$$

Indeed the finite-sector inequality follows directly by summing $\log t\ge1+x-e^x/t$ on energy transitions within that sector. The two averages satisfy

$$
p=\left\langle g^2(1-D_\Lambda/n)\frac{a-D_\Lambda}{V-n}\right\rangle
\ge\frac{a}{V-n}\Pr(D_\Lambda=0),\qquad q\le\alpha+1/n.
$$

The second bound uses that $B_{ij}B_{ij}^\dagger$ requires $i$ occupied and $D_\Lambda\le\alpha n+1$. Since $a/V$ stays bounded away from zero, send $V\to\infty$ first and then $\ell\to\infty$ at fixed $\alpha,x$. Sending $\alpha\downarrow0$ and finally $x\to+\infty$ gives zero limiting probability of an empty up box. Applying the same proof to down holes, whose number is $V-b$, excludes a box with no down vacancy. This proves the projection claim. Together with $Z_{m+1}\le Z_m$ it proves the ratio theorem.

## 5. Softening the spin cutoff

Let $\widehat S$ denote the nonnegative total-spin quantum number operator. For $K\ge1$ put

$$
g_{K,m}(s)=\frac{K}{2s+K}\exp[-(m-s)_+/K],
\qquad F(s)=(2s+1)g_{K,m}(s).
$$

For any positive spin scalar $M$ at fixed $N$, denote the trace in spin projection $p$ by $Z_p(M)$. As $F$ is nondecreasing, its increments are nonnegative starting at $p=m_0$, with previous value zero at that first point. Summation over multiplets gives

$$
\operatorname{Tr}_N(g_{K,m}M)=\sum_{p\ge m_0}\big[F(p)-F(p-1)\big]Z_p(M).
$$

Here increments are taken in steps of one up to the largest available spin. For $s\ge m$, $F(s)\ge1$. Consequently $Z_m(M)\le\operatorname{Tr}_N(g_{K,m}M)$. Any spin-projection uniform angular trace inequality for the unweighted projections holds with this weight by nonnegative summation.

For $T\in I$ and $N/V\in D$, pick $d,V_0$ from the theorem for $\varepsilon=1/(2K)$. For $V\ge V_0$ and $0\le m\le dV$,

$$
\operatorname{Tr}_N(g_{K,m}e^{-\beta H})
\le K Z_m+\sum_{j=1}^{m-m_0} K e^{-j/K} Z_{m-j}
\le \frac{K}{1-e^{-1/(2K)}} Z_m . \tag{5}
$$

In the first inequality the sum over all increments at $p\ge m$ is at most $K$ and the lower increments are bounded by their endpoint values. This comparison requires the ratio theorem only for the original unperturbed Gibbs traces.

Furthermore $\log g_{K,m}$ is $3/K$-Lipschitz independently of $m$. A local neutral polynomial $B$ of fermion degree $D_B$ changes total spin by at most $D_B/2$ since the fermion fields transform as spinors. Group the blocks $P_{s'} B P_s$ by their integer difference $s'-s$. Within each group their domains and ranges are mutually orthogonal. As in Lemma B of [the balanced-sector argument](https://github.com/wjw12/hubbard-2d-certificates/blob/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature/balanced.md),

$$
\|[\log g_{K,m}(\widehat S),B]\|
\le \frac{3 D_B(D_B+1)}{2K}\|B\|. \tag{6}
$$

## 6. Application to H6

On $I=[24983/100000,319/1000]$ put $\lambda=2001/2000$ and $q=\lambda/8$. The [finite identities and interpolation](../README.md) give a strict radial margin and the [angular proof](../review/ANGULAR.md) gives the weighted trace bound. With these inputs the [neutral-test proof](../review/NEUTRAL.md) gives one fixed $K$ and one additive constant, simultaneously for every allowed $m$. This uses (6) above with $K$ going to infinity in a contradiction sequence. For this step no trace ratio is assumed. A divergent additive violation, after division by $W_0=\sum_iw_i$, gives only $\omega(Q)\ge16T/(\pi\lambda)$. The contradiction uses the **strict** upper bound on the certificate side.

Fix this $K$ before choosing $d,V_0$. Write $S$ for the Hermitian part of the rotated Hamiltonian as in [ROTATION.md](../review/ROTATION.md), and $Z_g(F)=\operatorname{Tr}_N g_{K,m}(\widehat S)e^{-\beta F}$. For the target projection the comparison is
$$
\frac{Z_m(e^{-\beta S})}{Z_m}
\le \frac{Z_g(S)}{Z_g(H)}
   \frac{Z_g(H)}{Z_m}
\le C (R/a_0)^{\pi\beta q^2\,16T/(\pi\lambda)}
   \frac{K}{1-e^{-1/(2K)}} .
$$
Here $Z_m=Z_m(e^{-\beta H})$, and only the second ratio uses (5). Combining this with the $\,(R/a_0)^{-4q}$ factor of the target-sector trace inequality gives exponent $\lambda/4$. Spin flip handles negative projections. Thus on any compact interior density interval $D$ the claim holds for $|N_\uparrow-N_\downarrow|\le2dV$, absorbing all $V<V_0$ by the operator norm bound. The high-temperature estimate of ROTATION.md Section 6 holds for all projections.

### Density endpoints

There are two ways to cover the remaining densities. One is to choose $D=[10^{-18},2-10^{-18}]$ and use the [dilute-spin theorem](SATURATION.md) outside it. This works since the total particle or total vacancy density is then below $10^{-18}$, and $0.245<24983/100000$. A direct argument requiring no numerical constants follows.

One can take the constants uniform over **all** densities. For densities approaching zero use the perturbed spin-sector Gibbs state of $H_b$ directly. For any site $i$ and spin $\sigma$, average the scalar Gibbs inequality for $B=c^\dagger_{j\sigma}c_{i\sigma}$ over $j\ne i$. The commutator with $H_b$ is uniformly bounded by locality and bounded local coefficients. With $r_\sigma=N_\sigma/(V-1)$ and $x>0$,

$$
(1+x)\big(\langle n_{i\sigma}\rangle-r_\sigma\big)\le C_I+e^x r_\sigma.
$$

Taking densities sufficiently small makes every local occupation arbitrarily small, uniformly in the perturbation parameters and large volume. On the fixed support of $Q$, the probability of a nonempty region is at most the sum of its local occupancies. Since $Q$ and its adjoint kill the vacuum, its expectation is bounded by its norm times this probability. The argument for density approaching two uses holes and the filled state. Thus outside a fixed compact interior density interval the radial cost is uniformly below the positive threshold $16T/(\pi\lambda)$ and the original unweighted angular estimate applies. Combining the two ranges finishes the extension.

The polarization width and prefactor are existence statements. This argument does not certify every extensive spin imbalance and makes no assertion about a transition temperature.
