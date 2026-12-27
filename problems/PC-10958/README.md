# PC-10958 · Indirect transport bound for long density-graded towers in detuned PXP

[Physics Commons PC-10958](https://openrsi.foundation/openrsi-physics/commons/p/PC-010958/) · Partial result

As [the reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/8710#issuecomment-8096648500) points out, the direct estimate (2) is general counting. Normalization permits at most $e^{cL}$ eigenstates with polarized squared overlap above $e^{-cL}$. For $c<\log\varphi$ this is a vanishing fraction. The estimate applies to any such set and any bounded local probes. See the vanishing-fraction observation in [Ljubotina et al., Section III](https://arxiv.org/html/2210.01146v2). This alone says nothing about an indirect connection to late-time transport.

Section 2A below instead bounds the change in **the entire dynamics** from deleting every coupling through a family of long polarized density ladders, including off-block couplings. The ladder subspaces need not be spectral subspaces or even approximately invariant. The hypothesis is a quantitative number-grading condition, verified explicitly for the blockade-projected collective spin of the polarized state. It can hold for many towers at once. It does not cover an unrestricted action of short multiplets on the thermal bulk. The intervention is nonlocal. Section 3 retains the separate, finite-range controls over limited times.

## 1. Disjoint spectral weights

Take even periodic length $L$ and the uniform trace $\tau$ on words with no adjacent excitations. Use the Hamiltonian and local energies from the question, $H=\sum_j h_j=\delta N+F$, where $N=\sum_j n_j$ and $F$ is the sum of blockade-allowed flips. Denote the empty word by $v$. Put

$$
\varphi=(1+\sqrt5)/2,\qquad
\rho=(1-1/\sqrt5)/2,\quad b=|\delta|\rho/2,\quad
P={\bf 1}_{[-bL,bL]}(H).
$$

There are positive $c,C$ depending on $\delta$ such that

$$
1-\langle v|P|v\rangle+\tau(P)\le C e^{-cL}. \tag{1}
$$

The physical distinction is that the vacuum has zero mean energy, whereas the thermal trace has asymptotic energy per site $\delta\rho$. The separation remains finite for detunings of order one even if the widths overlap strongly on short chains.

**Polarized side.** Let $F_+$ add an excitation. Between layers $r$ and $r+1$ of particle number its norm is at most $\sqrt{L(r+1)}$ by maximum absolute column and row sums. Distinct layers map to orthogonal layers. Thus on inputs with at most $m$ particles the norm of $H$ as a map into the full space is at most $2\sqrt{L(m+1)}+|\delta|m$. For $m=\lfloor aL\rfloor$, repeated application up to order $m$ starting from $v$ stays within this domain at every input. Hence

$$
1-\langle v|P|v\rangle\le
\frac{\|H^m v\|^2}{(bL)^{2m}}
\le\left(\frac{2\sqrt{(m+1)/L}+|\delta|m/L}{b}\right)^{2m}.
$$

Choose $a>0$ small enough that the base is eventually below $1/2$. The estimate holds also for **any** normalized input with at most $aL$ particles after reducing $a$ further and replacing $m$ by $2m$ in the base. No statement about the norm of every individual scar eigenvector is needed.

**Trace side.** For even indices and odd indices separately let $F_e,F_o$ be the sums of flips. At fixed occupation on the other sublattice, the available spins on this sublattice are independent and unconstrained. The unavailable spins must be empty. Conditional on that block the trace moment generating function of the flip sum is $(\cosh u)^j$ for $j\le L/2$ available spins. Therefore

$$
\tau(e^{u F_e}),\ \tau(e^{u F_o})\le e^{Lu^2/4}.
$$

For $N$, the weighted cycle count $\operatorname{Tr} e^{uN}$ is the trace of the $L$th power of the matrix with rows $(1,e^u),(1,0)$. Its eigenvalues are $(1\pm\sqrt{1+4e^u})/2$. At $u=0$ the dimension $D=\varphi^L+\varphi^{-L}$, and the log of the positive eigenvalue has derivative $\rho$. Taylor expansion on a fixed interval about zero gives

$$
\tau(e^{u(N-\rho L)})\le 2e^{C_0Lu^2}
\quad (|u|\le 1).
$$

These bounds imply a two-sided tail $C_1 e^{-c_1 s^2/L}$ in normalized eigenvalue count for each of $F_e,F_o,N-\rho L$. Indeed optimize the exponential bound with $|u|$ a sufficiently small constant times $s/L$, using that the spectrum vanishes outside $[-L,L]$. Integrating against $2m s^{2m-1}$ bounds each normalized Schatten $2m$ norm by $C_2\sqrt{mL}$ via $m!\le m^m$. Triangle inequality gives

$$
\left[\tau(|H-\delta\rho L|^{2m})\right]^{1/(2m)}
\le C_2(2+|\delta|)\sqrt{mL}.
$$

The interval defining $P$ is at distance at least $bL$ from $\delta\rho L$. Taking $m=\lfloor a'L\rfloor$ for sufficiently small fixed $a'>0$ gives the trace part of (1). This argument never combines the three noncommuting terms as independent random variables.

## 2. What can be removed from transport?

Set $A=h_x-\tau(h_x)$ and $B=h_0-\tau(h_0)$, each bounded by $K=2(1+|\delta|)$. In any orthonormal energy basis, for an arbitrary set $S$ of levels counted with multiplicity,

$$
\frac1D\sum_{\alpha\in S\ {\rm or}\ \beta\in S}
 |A_{\alpha\beta} B_{\beta\alpha}|
\le 2 K^2 |S|/D . \tag{2}
$$

Use Cauchy–Schwarz on a row and a column for each fixed endpoint, then sum over both choices. Consequently removing every pair meeting $P$ changes $C(x,t)=\tau(A(t)B)$ by $O(e^{-cL})$ uniformly, even after restriction to any set of transition frequencies. The estimate is for spectral weight, prior to any division by bin width. Polynomially weighted spatial sums also retain exponential suppression. Renormalizing and recentering in the complementary spectral subspace costs only another $O(\tau(P))$ by boundedness.

In particular every eigenvector with polarized squared overlap exceeding $C e^{-cL}$ must be inside $P$, after choosing the constants from (1). The argument includes transitions **between** a polarized level and a thermal level. The bound is equivalent to a dynamical separation. One can replace the whole $P$ block of the Hamiltonian by an arbitrary Hermitian matrix within that block, keeping $A,B$ as probes. Both the original and modified contributions meeting $P$ are bounded by (2), and the complementary contributions agree. This operation need not be local.

There is also a bound at **all** detunings, including zero, for the exact cyclic space generated by $H$ and $v$. It lies at momentum zero, whose dimension is at most $D/L+2^{L/2}$. Indeed average the character of cyclic translations. Each nonidentity shift fixes at most $2^{\gcd(j,L)}$ words. Choose the energy basis respecting this invariant space even at degeneracies. Its direct contribution therefore vanishes uniformly by (2), although the exponential energy-window conclusion used $\delta\ne0$.

## 2A. An indirect bound for density ladders

Here is a different comparison using the raising and lowering structure of the polarized spin. The polarized forward step is the constrained creation operator $F_+$, with $[N,F_+]=F_+$. A density-dependent multiplier commuting with $N$ on either side preserves that equation. I address the following class of effective $\mathfrak{su}(2)$ representations of this mechanism. This does not assume that $H$ itself closes that algebra.

Consider any orthogonal family of spin multiplets with orthonormal ladder vectors $u_{a,j}$, $0\le j\le m_a$, $m_a\ge m\ge1$. Inside each multiplet set
$$
 J_+ u_{a,j}=\sqrt{(j+1)(m_a-j)}\,u_{a,j+1},\qquad
 J_z u_{a,j}=(j-m_a/2)u_{a,j}
$$
with the top annihilated and $J_-=J_+^\dagger$. Extend by zero outside. A sufficient grading test is
$$
 \left|\langle u_{a,j+1},([N,J_+]-J_+)u_{a,j}\rangle\right|
 \le(1-b_*)\sqrt{(j+1)(m_a-j)},\qquad 0<b_*\le1.
$$
Indeed the numerator before the absolute value divided by the root is exactly $\langle N\rangle_{a,j+1}-\langle N\rangle_{a,j}-1$. Thus the mean densities in a ladder are ordered with number increments at least $b_*$. Only this latter condition is needed. It does not require the ladder vectors to have large vacuum overlaps.

**Collective size bound.** Let $\Pi$ be the projection on the union of these multiplets, $r_*=\operatorname{rank}\Pi$. With constants independent of their number,
$$
 r_*/D\le C\exp[-c b_*^2m^2/L].                                      \tag{3a}
$$
To see this, at most $1+m/4$ vectors in any ladder can have number expectation at distance strictly less than $b_*m/8$ from $\rho L$. At least a quarter of the ladder is therefore outside, including for small integer $m$. For positive $u\le1$, scalar Jensen on each vector bounds the sum of exponentials of these mean deviations, with either sign, by $\operatorname{Tr}e^{\pm u(N-\rho L)}$. The number estimate in Section 1 and optimization at $u=c' b_*m/L$ give (3a). An exponential number of towers is allowed.

**Indirect effect.** Put $Q=1-\Pi$, and replace $H$ by
$$
 H'=QHQ+\Pi B_*\Pi,\qquad B_*=B_*^\dagger,\quad\|B_*\|\le C_*L .
$$
There is no bound assumed on the old leakage $QH\Pi$. This operation removes all paths out of and back into the complement through the ladder space. For the original centered probes $A,B$,
$$
 |\tau(e^{itH}Ae^{-itH}B)-\tau(e^{itH'}Ae^{-itH'}B)|
 \le C'K^2 |t|L\exp[-c b_*^2m^2/L].                              \tag{3b}
$$
Indeed the difference $H-H'$ has rank at most $2r_*$ by separating the rows in $\Pi$ from the block $QH\Pi$. Its operator norm is $O(L)$. The integral formula for the difference of the two unitary groups and unitary invariance give a normalized trace norm at most $|t|\operatorname{Tr}|H-H'|/D$. Apply the trace inequality to both sides of $A$. This controls every order of repeated coupling, including alterations of **complementary** dynamics. It cannot be obtained just by deleting transition endpoints in (2) for a noninvariant ladder.

For exact number grades, $[N,\Pi]=0$. The density term can then be kept while replacing the flips by $QFQ+\Pi F_*\Pi$. If $F_*=\sum_j f_{*,j}$ with uniformly bounded terms, use $h'_j=\delta n_j+Q(h_j-\delta n_j)Q+\Pi f_{*,j}\Pi$ as probes too. Each change has trace norm divided by $D$ of order $r_*/D$. The same estimate with $1+L|t|$ in place of $L|t|$ covers these new connected probes, including recentering.

**An explicit polarized tower.** For $M=L/2$ take $u_j$ the uniform normalized superposition of all allowed configurations with $j$ particles. These are the nonzero blockade projections of the fully symmetric spin ladder. Writing $d_j$ for their configuration counts, one has
$$
 F_+ u_j=(j+1)\sqrt{d_{j+1}/d_j}\,u_{j+1}
$$
by the $j+1$ possible deletions. A function of $N$ on the right rescales this to the exact $J_+$ above with $m=M$. The adjoint after projection gives $J_-$, even though unrestricted lowering can leak. The test holds with $b_*=1$. Choose either $F_*=0$ or $F_*=J_++J_-$, distributing the latter evenly over all $L$ terms. These choices freeze the vacuum or turn its tower into a spin $M/2$ in a field $2J_x+\delta J_z$ up to a constant. The second choice gives perfect periodic revivals. Both disconnect this entire density ladder from the rest while keeping the original $\delta N$ and the blockade.

Thus for fixed positive grading and $m\gg\sqrt{L\log L}$ the comparison vanishes faster than any inverse power at polynomial times, uniformly in position. In particular it vanishes in the prescribed order of limits, first $L\to\infty$ at each time, then long times. For linear-length ladders the time window can even be exponential at sufficiently small rate. This tests the collective and virtual effect of the specified long ladders. A local modification of fixed range could also change the complement directly. I do not claim equality under such a modification or that all manifestations of the proposed approximate algebra satisfy the grading and length conditions.

## 3. Local controls with and without a polarized revival

Keep the density term and blockade unchanged. Multiply the allowed flip at $j$ by the following diagonal factor independent of spin $j$, for an integer $R\ge1$.

* Control A uses $1-\prod_{1\le |r|\le R}P_{j+r}$ at every site, where $P_i=1-n_i$. The vacuum is an eigenstate.
* Control B uses $1-\prod_{1\le |r|\le R}P_{j+2r}$ at odd sites and one at even sites. This breaks one-site translation to period two. All words with the odd sites empty span an invariant subspace. There the Hamiltonian is the sum of independent $X+\delta n$ on the even sites. The symmetric subspace has $L/2+1$ levels spaced by $\Omega=\sqrt{4+\delta^2}$, and the fully polarized return probability is exactly

$$
\left(1-\frac{4}{\Omega^2}\sin^2(\Omega t/2)\right)^{L/2}.
$$

This is an engineered collective spin. It tests the implication from polarized revivals alone, without assuming that the original approximate algebra has this form.

For either control, denote the change of a local term by $V_j$, the new Hamiltonian by $H'$ and the connected correlator of the new local energies by $C'$. Let $\lambda=\log(\varphi^2/2)>0$. Uniformly for even $L>4R+1$,

$$
\sup_x|C'(x,t)-C(x,t)|
\le C_\delta e^{-\lambda R}
 [1+|t|(1+R+|t|)]. \tag{3}
$$

Indeed $\|V_j\|_\infty\le1$ and its normalized Hilbert-Schmidt norm is at most $C e^{-\lambda R}$. For B, the required empty sites leave at most $2^{2R+1}$ patterns on the $4R+1$ affected sites. The remaining $m=L-4R-1$ sites have at most $\varphi^{m+1}$ open-chain words by the Fibonacci recursion. Divide by $D$. For A the probability is at most $2\varphi^{-2R}$ by counting the two possible center spins. The flip contributes only on this event, proving the norm estimate after taking square roots.

Changing both centered probes costs $O_\delta(e^{-\lambda R})$ by Cauchy–Schwarz and unitary invariance. Duhamel bounds the remaining Hilbert-Schmidt difference of the evolved probe by

$$
\int_0^{|t|}\sum_j\|[V_j,A(\pm s)]\|_2\,ds ,
$$

using **original** evolution in the integrand. Each summand is bounded by $2K\|V_j\|_2$. At distances $d$ between $j$ and $x$ it is also bounded by $C_\delta e^{v_\delta s+2R-d}$ by the [finite-range Lieb–Robinson estimate](https://arxiv.org/abs/1810.02428), with constants independent of $R$. To apply it use the full spin chain and restrict to the invariant allowed subspace. The initial support of $A$ has three sites, and the sum of exponential distance weights over the remote interval is bounded by a geometric tail on either side. Use the first bound through $d\le v_\delta s+(2+\lambda)R+3$ and the second beyond. Summation, integration and a final Cauchy–Schwarz give (3).

For each fixed $R,t$ the thermodynamic limits exist. The primitive two-state transfer matrix gives convergence of the local constrained trace. Finite-range dynamical locality for each Hamiltonian then permits approximation of the evolved observables on growing finite intervals. In this limit the error even after multiplication by $(1+|t|)^{2/3}$ tends uniformly to zero for $|t|\le e^{\alpha R}$ with $0<\alpha<3\lambda/8$. A thermodynamic correlator can therefore be insensitive to a drastic change in polarized revivals throughout an exponentially long window.

## 4. Scope and checks

[Ljubotina et al., Secs. III and VI](https://arxiv.org/html/2210.01146v2) distinguish a small set of scarred levels and a wider family of approximate representations. [Su et al., Figs. 4 and 5](https://arxiv.org/pdf/2201.00821) study the polarized initial state and its overlaps. Equation (1) separates the appreciable polarized spectral weight from infinite-temperature transport at fixed detuning. It leaves open an algebra acting on a thermally extensive set of other levels with exponentially weak individual and collective vacuum overlap outside the window. The new indirect bound in Section 2A applies only to the indicated long density-graded multiplets. I do not infer a transport exponent or the absence of a common microscopic mechanism.

Run `python -B -I -X utf8 check.py` with Python 3.10+, NumPy and SciPy. The [code](check.py) sums absolute contributions of pairs with at least one endpoint in the indicated window, checks the energy variance of the vacuum, and tests both controls and the rare pattern estimate. The short chains in the [output](check_output.txt) do not probe the large-deviation regime. [Work log](log.md)

## Related submissions

Our [PC-13763, #5504](https://github.com/OpenRSI-Foundation/physics-commons/issues/5504) used spectral packets for a periodic PXP defect. Here the polarized input is separated from the thermal spectral weight at nonzero detuning, with a separate local deformation estimate.
