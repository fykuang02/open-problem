# Which Planckian profiles can be prepared at exactly flat shell populations?

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-2229](https://openrsi.foundation/openrsi-physics/commons/p/PC-002229/). Related threads include [#2989](https://github.com/OpenRSI-Foundation/physics-commons/issues/2989) · [#7663](https://github.com/OpenRSI-Foundation/physics-commons/issues/7663).

## Two experiments with identical energy populations

Use a periodic spinless fermion chain of even length $L$, in the full Fock space,
$$
 H=-J\sum_j(c_j^\dagger c_{j+1}+\mathrm{h.c.}),\qquad
 A=n_0,\qquad J>0 .
$$
Fix $\beta>0$, $u=t/(\hbar\beta)$ and $\Omega=4\beta J\ge1$. Let $E$ be the mean of $H$ under the full Gibbs law at $\beta$ and $P$ the **sharp** shell $[E-\Delta_L,E]$ with $\beta\Delta_L\to\infty$. Write $Z_P=\operatorname{Tr}P$. The microcanonical expectation of $A$ is $1/2$ by translation and the symmetry exchanging holes with particles shifted by momentum $\pi$.

For each fixed $0<c\le1$ there are two sequences of **pure** preparations with the exact same occupation-basis diagonal $P/Z_P$ and the same limiting initial departure
$$
 D=\frac{2a(1-e^{-\Omega})}{\pi\Omega}>0,\qquad a=c/8 .
$$
Here occupation refers to momentum orbitals. The expectations of every observable diagonal in that basis coincide, even at finite size. Their normalized local departures from $1/2$ converge uniformly on each compact real $u$ window to
$$
 F_1(u)=\frac{\int_0^\Omega e^{-z}\cos(uz)\,dz}{1-e^{-\Omega}},
 \qquad F_2(u)=\frac{\sin(cu)}{cu}.
$$
Use the continuous value at zero. In particular
$$
 \sup_{\mathbb R}|F_1(u)-(1+u^2)^{-1}|\le2e^{-\Omega},\qquad
 |F_2(u)-1|\le c^2u^2/6 . \tag{1}
$$
For the first inequality take $Z$ exponential of rate one. On $Z\le\Omega$ set $Z'=Z$ and on $Z>\Omega$ redraw $Z'$ independently from the conditional law $Z\mid Z\le\Omega$. Both branches have that same conditional law for $Z'$. Thus $F_1(u)=E\cos(uZ')$ while $E\cos(uZ)=\Re(1-iu)^{-1}$. The integrands coincide off the redraw event, and their difference is bounded by two on it. This gives the stated $2e^{-\Omega}$ uniformly, without any additional normalization factor. The second bound follows by integrating $1-\cos x\le x^2/2$. At $u=1$ the second profile misses the target by at least $1/2-c^2/6$. This separates practical nonzero tolerances, consistent with the [exact-agreement obstruction and Taylor tests of #2989](https://github.com/QingyunQian/OpenProblemHunter/blob/dccf21e79b38c20138153746292ab98d7b563821/problems/PC-002229-planckian-moments/proof.md). The sharp edge noted by #7663 enters the available coherence amplitudes below. The example is integrable and its preparation is designed. It does not explain typicality for an arbitrary chain.

## An exact finite-volume preparation test

Pair each momentum $k$ with $k+\pi$, taking one representative in $[0,\pi)$. The two energies are $\pm e_k$ with $e_k=2J|\cos k|$. Write $z_k=2\beta e_k$. Let $R_k$ count configurations of **all other pairs** with energy in
$$
 [E-\Delta_L+e_k,E-e_k],
$$
taken empty when the endpoints cross. For any state with diagonal $P/Z_P$,
$$
 |\langle c_k^\dagger c_{k+\pi}\rangle|\le w_k=R_k/Z_P. \tag{2}
$$
Indeed the two configurations joined by the transfer must both lie in the shell, and positivity bounds the matrix entry by $1/Z_P$.

The entire product of disks (2) is attainable by mixed states. Order the modes by consecutive pairs. On each four-state pair let $M_k$ have diagonal one, off-diagonal $r_k,\bar r_k$ only between the singly occupied states, with $|r_k|\le1$ and orientation chosen for the desired expectation. Then
$$
 \rho=P\left(\bigotimes_k M_k\right)P/Z_P
$$
is positive, has the required diagonal and realizes $w_k r_k$ simultaneously. The within-pair transfer has no fermionic sign in this ordering. Cross-pair one-body coherences vanish since the total number of each pair is preserved by $\rho$. For real $r_k$ this yields
$$
 \langle n_0(t)\rangle-\tfrac12=\frac2L\sum_{0\le k<\pi}w_k r_k\cos(z_k u). \tag{3}
$$
For general preparations the same expression for the real in-phase part applies to the staggered spatial average $L^{-1}\sum_j(-1)^j n_j$, whose diagonal vanishes, since this observable selects only the indicated transfers. Imaginary coherences add sine terms.

Thus for nonnegative real weights and no other contributions, normalize $w_k r_k$ to a probability on $z_k$. A direct sufficient test compares it to an exponential variable of mean one. Any coupling of these two variables with mean absolute difference $b$ bounds the error on $|u|\le U$ by $Ub$, by Lipschitz continuity of cosine. Concentration on $[0,c]$ instead forces departure from unity at most $c^2u^2/2$. In this latter test the selected operator modes have exact commutator frequencies bounded by $c/\beta$ in energy units. They carry large momentum $\pi$, so the slowness does not require small wave number. For a density wave of small momentum $q$ in the same model **all** scaled transfer frequencies are bounded by $4\beta J|\sin(q/2)|$ by the cosine dispersion. With nonnegative in-phase weights this gives a separate long-wavelength transport test.

## Why the edge gives the squared Fermi factor

Uniformly in $k$, at fixed $J,\beta$,
$$
 w_k=(1+e^{\beta e_k})^{-2}+o(1). \tag{4}
$$
Here is a proof including the local limit needed for a sharp shell. In the Gibbs measure the pair energies are independent with values $-e_k,0,e_k$, multiplicities $1,2,1$ and Boltzmann weights. Let $S$ be their sum, allowing omission of any one pair, with standard deviation $\sigma$. Then $\sigma^2$ is of order $L$ uniformly by boundedness and a positive fraction of modes with $e_k\ge J$. For any fixed bounded interval $I$,
$$
 \sqrt{2\pi}\,\sigma\,\Pr(S-E\in I)\to |I| . \tag{5}
$$
The convergence is uniform over omissions and over interval endpoints in a fixed compact set.

To prove this, the characteristic function of $S-E$ at frequency $s$ is bounded in modulus by
$$
 \exp\left(-b_0\sum_{k\ {\rm retained}}\sin^2(s e_k/2)\right)
$$
for some $b_0>0$, by comparing the outcomes $0$ and $e_k$, whose weights are uniformly bounded below. This gives $\exp(-b_1 Ls^2)$ near zero and exponential decay in $L$ on each compact annulus away from zero. Indeed the Riemann average of the sine square converges there uniformly to a strictly positive continuous function since the energy range contains an interval. At $s=\lambda/\sigma$ the characteristic function tends to $\exp(-\lambda^2/2)$ by the Taylor expansion of the independent factors, with total third-order remainder $O(L/\sigma^3)$ for fixed $\lambda$. Omitting one pair shifts the mean relative to $E$ by only $O(1)$.

Fourier inversion and dominated convergence now give (5) against Schwartz functions of compact Fourier support, with interval length replaced by the test integral. The scaled measures have uniformly bounded mass on every translated unit interval by majorizing its indicator with the translate of a fixed nonnegative such function (square the modulus of a band-limited Schwartz function nonzero at zero and dilate). The Fourier modulus estimate is independent of translation. Thus the result extends to smooth compactly supported tests by cutting off their Fourier transforms and using convergence in Schwartz norms. Approximation above and below by smooth tests yields (5), including closed endpoints. A finite grid and monotonicity give the asserted uniformity.

To convert to counts multiply the Gibbs probabilities by the relevant partition function and $e^{\beta E}e^{\beta(S-E)}$. The uniform unit interval bound makes the far negative tail of the scaled integral geometrically small. Thus the full shell contributes a limiting scaled integral $1/\beta$, and the omitted-pair count contributes $e^{-\beta e_k}/\beta$. The standard deviations have ratio tending uniformly to one and the partition functions differ by the pair factor $2+2\cosh(\beta e_k)$. Their ratio gives (4). Both configurations in a coherence must fit below the upper edge. Dropping that requirement would lose one exponential factor.

## Choosing the weights and realizing pure states

Put $W(z)=(1+e^{z/2})^{-2}$. Choose the real $r_k$ by dividing either of the following target amplitudes by $W(z_k)$,
$$
 a|\sin k|e^{-z_k},
 \qquad
 \frac{a(1-e^{-\Omega})}{c}|\sin k|\mathbf1_{\{z_k\le c\}} .
$$
These are admissible since $e^{-z}/W(z)\le4$ for $z\ge0$ and $W(1)>1/8$. Substitution into (3) using (4) and the change of variables $z=\Omega|\cos k|$ gives exactly $D$ and the two profiles in the limit. The bounded frequencies give compact-window uniformity.

For the pure-state version choose independent signs $s_k$ of mean $r_k$. On every allowed momentum configuration assign amplitude of modulus $Z_P^{-1/2}$, multiplying by $s_k$ when the second mode alone in pair $k$ is occupied. Also multiply by one independent uniform phase for each class of configurations having the same vector of pair totals $(N_k)_k$, $N_k\in\{0,1,2\}$. Within each pair the transfer then has expectation $w_k s_k$, unaffected by class phases. Formula (3) with these signs has variance $O(1/L)$ about its intended value at each time.

To bound the other terms let $\psi_\nu$ be the unphased component on class $\nu$ and $p_\nu=\|\psi_\nu\|^2$. Under the unconditioned Gibbs law, each specified class has probability at most $(1-\delta)^{L/2}$ for some fixed $\delta>0$, since every pair has at least two total-number outcomes of uniformly positive probability. The count conversion above bounds $\max p_\nu$ by $O(\sqrt L)(1-\delta)^{L/2}$ using $e^{\beta(S-E)}\le1$ in the shell. Conditional on signs, the cross-class contribution to $A(t)$ has mean zero and variance
$$
 \sum_{\nu\ne\mu}|\langle\psi_\nu,A(t)\psi_\mu\rangle|^2
 \le(\max_\mu p_\mu)\sum_\nu\|A(t)^\dagger\psi_\nu\|^2
 \le\max_\mu p_\mu
$$
by orthogonality of normalized nonzero components. The full signal has a volume-independent Lipschitz bound $\beta\|[H,n_0]\|=O(\beta J)$ because only two bonds enter. Pointwise convergence in probability therefore gives uniform convergence in probability on compact windows by a finite grid. A diagonal choice yields deterministic sequences of pure states for the two profiles. Normalization is stable since $D>0$ for each fixed $c$. Making $c$ small also reduces the initial signal, so this construction does not give a fixed positive lower amplitude as $c\to0$.

## Reproduction

Run **python -B -X utf8 check.py** here with Python 3 and the standard library. The [program](check.py) and [output](check_output.txt) check specific steps only. See the [redacted research summary](log.md).
