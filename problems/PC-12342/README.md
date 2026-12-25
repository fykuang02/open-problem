# PC-12342. Thermal mutual information with extensive classical controls

**Partial result.** Let the left part consist of a classical register $X$ and a spin register $A$ of dimension $2^\ell$. The right part $B$ can have arbitrary finite dimension and arbitrary interactions. Suppose the Hamiltonian is block diagonal in $X$ and in block $x$ has the form
$$
 E_x+F_x+H_B+\sum_{a=1}^b c_a\otimes B_a.
$$
Here $E_x$ is scalar, $b\le 2\ell$, the $c_i$ are Majoranas generating the full matrix algebra on $A$, $F_x$ is even quadratic with single-particle energies in $[0,W]$, and $B_a$ are fixed self-adjoint operators on $B$ of norm at most $J$. Tensor products across the cut are ordinary spin products. The distribution of $x$ in thermal equilibrium is unrestricted. Uniformly in all dimensions and coefficients,
$$
 I(XA:B)\le C_b\log^3(2+\beta(W+J)).
 \tag{1}
$$
In particular an arbitrarily long row of conserved control spins can change all the hopping, pairing and on-site coefficients. For a local example put a control and a dynamical qubit at each left site, order Jordan–Wigner from the cut, and use terms $Z_i^{\rm ctrl}X_i^{\rm dyn}X_{i+1}^{\rm dyn}$ and transverse fields $Z_i^{\rm dyn}$ on the dynamical spins. Add arbitrary bounded finite-range diagonal interactions on the controls, couple the end $X^{\rm dyn}$ to a bounded operator near the cut and use any bounded finite-range interacting right chain. Bandedness gives a uniform $W$. The controls can be distributed over sites since the register regrouping is within the left side. The bound applies at any cut satisfying these hypotheses.

The [general problem](https://arxiv.org/abs/2007.11174) remains open. [Qian and Yu, #3950](https://github.com/OpenRSI-Foundation/physics-commons/issues/3950) give a stronger logarithmic bound for one fixed quadratic half. The extra quantity here is the information carried across the cut by the choice of quadratic Hamiltonian. Simply revealing all the conserved bits costs an extensive entropy.

## 1. Separate the two costs

The chain rule gives
$$
 I(XA:B)=I(X:B)+\sum_x p_x I(A:B)_{\rho^x}.
$$
Use the [residual singular-value inequality in revision 2 of #3950](https://github.com/QingyunQian/OpenProblemHunter/blob/fbe174a9b05cdf5d1d9ef9d99943a08321a8bbea/problems/PC-012342/revision-2/proof.md) on the second term, block by block. Specifically take the Majoranas $d_i=iP_Ac_i$, with $P_A$ fermion parity. They result from a common unitary conjugation by $\exp(i\pi P_A/4)$. The commutators of $F_x$ with these operators close on their span. Also $[c_a,d_i]=0$ unless $i=a$. Thus at most $b$ columns of the residual survive, each of thermal symmetrized Hilbert norm at most $2J$. That inequality gives $24b\log(1+2\sqrt b\beta J)$ in every sector.

## 2. A stability bound after tracing out the bath

For $0\le r\le\beta$ use the **free** kernels
$$
 K^x_{ab}(r)=\frac{\operatorname{Tr} e^{-(\beta-r)F_x}c_a e^{-rF_x}c_b}{\operatorname{Tr}e^{-\beta F_x}}.
$$
Despite arbitrarily large interactions inside $B$, the normalized **coupled** marginals satisfy
$$
 \|\rho^x_B-\rho^y_B\|_1
 \le \beta^2 b^2 J^2\max_{ab}\sup_r |K^x_{ab}(r)-K^y_{ab}(r)|. \tag{2}
$$

Use two independent baths with mutually anticommuting Majoranas (multiply those of the second bath by the parity of the first). Keep free Hamiltonian $F=F_x+F_y$. Use coupling
$V(u)=\sum_a(\sqrt u\,c_a^x+\sqrt{1-u}\,c_a^y)\otimes B_a$.
Its free contraction kernel is $uK^x+(1-u)K^y$. Write $H_\pm=F+H_B\pm V(u)$ and
$N_O(u)=\operatorname{Tr}(e^{-\beta H_+}O)/\operatorname{Tr} e^{-\beta F}$ for an observable on $B$. The endpoint ratios $N_O/N_1$ give exactly the two desired expectations, since only even orders survive in the free Dyson expansion and free contractions specify each bath trace.

Differentiate that expansion in $u$. For each time-ordered word the bath trace is the Pfaffian of the contractions above the diagonal by thermal Wick factorization (diagonalize $F$ into independent fermionic modes). Differentiation marks a pair at $s<t$ and replaces its contraction by $\Delta K=K^x-K^y$. Its deletion sign is minus one to the number of remaining vertices strictly between $s$ and $t$. The other contractions form the Pfaffian of the remaining word. Resumming with the two marked $B$ operators retained gives exactly
$$
 N'_O=\sum_{ab}\int_{0<s<t<\beta}
 \Delta K_{ab}(t-s)
 \frac{\operatorname{Tr}\big[e^{-(\beta-t)H_+} B_a e^{-(t-s)H_-} B_b e^{-sH_+} O\big]}
 {\operatorname{Tr}e^{-\beta F}}\,ds\,dt.
$$
Indeed each intermediate vertex changes its coupling sign and the two deleted minus signs cancel. All rearrangements are valid in finite dimension. For example each contraction has modulus at most one by trace Hölder, and at order $2n$ the simplex factorial dominates $(2n-1)!!$ pairings times $n$ choices and any fixed exponential in $n$.

Total bath parity conjugates $H_+$ to $H_-$. Trace Hölder with exponents $\beta$ divided by the three respective time lengths bounds the trace ratio in the integrand by $J^2\|O\|N_1$. Apply this once for the numerator and once for the denominator of the normalized expectation. The factor two cancels the simplex factor $1/2$. Integrating and taking the dual norm proves (2).

## 3. A finite description at each precision

For $0<\eta\le1$ there is a label of log alphabet size at most
$$
 C_b m\log(2/\eta)\log(2m/\eta),\qquad
 m=1+\lceil\log_{3/2}(1+\beta W)\rceil, \tag{3}
$$
such that kernels with equal label are within $\eta$ in the maximum norm of (2). Take $\beta>0$, since at zero the assertion is immediate.

In each entry the normal-mode expansion is a sum of two Laplace transforms on $[0,W]$, at arguments $r$ and $\beta-r$. Each complex measure has total variation at most one. Indeed the coefficients of the annihilators in a Majorana have unit Euclidean norm, those of creators are their conjugates, and each pair product is divided by $1+e^{-\beta E}$. Use Cauchy–Schwarz. Assign energies once to the low bin $[0,1/\beta]$ or successive geometric bins $[u,3u/2]$ starting at $u=1/\beta$.

In a geometric bin expand $e^{-rE}$ in powers of $y=2(E-u)/u$. The absolute coefficient of power $k$ is at most $2^{-k}$ since $e^{-ru}(ru)^k/k!\le1$. In the low bin use $y=\beta E$ with coefficient bounded by $1/k!$. These estimates apply also to $\beta-r$. Keep the first $p=O(\log(2/\eta))$ moments, enough for both tails together to cost at most $\eta/4$ per kernel, by the variation bound. Quantize their real and imaginary parts on a grid of mesh $\eta/(100m)$. The summed coefficient bounds per bin are at most $e$, giving approximation error below $\eta/2$ including the tails. All moments have modulus at most one. Counting the grid entries proves (3).

## 4. Refinement without a volume factor

Let $C_k$ be the label at $\eta_k=2^{-k}/(1+\beta^2 b^2 J^2)$ and let $D_k$ record all labels through level $k$. Put $L=\log(2+\beta(W+J))$. Equation (3) gives $\log|C_k|\le C_b L(L+k)^2$. Within each value of $D_k$, (2) places every conditional $B$ state within trace norm $2^{-k}$ of the mean. Therefore the joint state of $C_{k+1},B$ in this cell has trace distance (half trace norm) at most $\delta_k=2^{-k-1}$ from the product of its marginals.

Use [Winter's conditional entropy continuity bound, Lemma 2](https://arxiv.org/abs/1507.07775) on the **new label** conditioned on $B$. In nats this yields
$$
 I(C_{k+1}:B\mid D_k)
 \le 2\delta_k \log |C_{k+1}|
 +(1+\delta_k)h_2(\delta_k/(1+\delta_k)),
$$
where $h_2$ is binary entropy. The same argument with $X$ replacing the new label forces $I(X:B\mid D_k)\to0$ for each finite system, regardless of the size of $X$. Hence $I(X:B)$ is bounded by $\log|C_0|$ plus the convergent sum of the displayed increments. This gives $O_b(L^3)$ uniformly before taking any volume limit. Together with Section 1 this proves (1).

## Check

Run `python -IB check.py` with NumPy. The test compares a direct derivative of a coupled expectation with signed and unsigned interval contractions for noncommuting boundary operators. It probes the sign in Section 2, independently of the covering and entropy estimates.
