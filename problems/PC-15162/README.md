# PC-15162 · A second-cumulant obstruction from an initial charge slab

[Physics Commons PC-15162](https://openrsi.foundation/openrsi-physics/commons/p/PC-015162/) · Partial result

Let $s$ and $c$ denote the charge variances per unit length in the initial state and its local stationary limit. Under a precise two-peak **linear response** hypothesis, the proposed identity requires

$$
s\le 2c.
$$

In fact the second derivative at zero on the interval side, per unit time, exceeds the proposed derivative by **at least** $v(s-2c)$ in the limit inferior, where $v>0$ is the mode speed. If an odd partner density is available with variance density $r$ in the normalization below, the bound improves to $v(s+r-2c)$. No assumption about deterministic propagation of the initial fluctuations in mean square is needed.

This imposes a compatibility condition on any general affirmative answer. I give pure exponentially clustering preparations with arbitrarily large $s$ at the same mean density, and a solvable stochastic illustration of the obstruction. I do not verify the dynamical hypotheses for a specific nonintegrable quantum Hamiltonian.

## 1. Precise assumptions

Use a translation-invariant finite-range quantum chain with finite local dimension and bounded local charge density $q_i$, even under reflection about the appropriate site. Orient the cut between sites 0 and 1, with positive current flowing to the right. Denote the integrated current there by $J(T)$ and at bond $X$ by $J_X(T)$. Thus
$Q_{[1,X]}(T)-Q_{[1,X]}=J(T)-J_X(T)$.
Assume the density and local current transform as a scalar and pseudoscalar, respectively. Write $(A,B)_u$ for the real symmetrized connected covariance in state $u$. The initial state $u=0$ and its stationary local limit $u=e$ are translation and reflection invariant and cluster exponentially on local observables. Use the usual clustering bound with at most polynomial prefactors in support sizes. Put

$$
C_u(z,T)=(q_z(T),q_0)_u,\qquad
s=\sum_z C_0(z,0)>0,\quad c=\sum_z C_e(z,0).
$$

These sums equal the large-block variance densities. The subscript 0 labels the preparation, not a temperature.

1. **Pulse response.** For $u=0,e$ assume
$$
\sum_z f(z/T) C_u(z,T)\longrightarrow
\tfrac12 s_u [f(v)+f(-v)],\qquad (s_0,s_e)=(s,c), \quad v>0. \tag{1}
$$
Only the continuous piecewise linear tests $(-x)_+$ and $\min((-x)_+,v)$ are required. One sufficient formulation is weak convergence against smooth compactly supported tests, uniform boundedness of total variation on compact rays, and uniformly negligible absolute first moments outside a large cone. Indeed smooth approximation on compact sets then suffices. Finite-range locality and clustering give exponential tails outside a sufficiently large cone by approximating each evolved operator within half the separation, using [Lieb–Robinson bounds](https://arxiv.org/abs/1810.02428). They do not alone give (1).

   The covariance in (1) is an ordinary response. Bias the initial state symmetrically by $e^{\epsilon q_0/2}$ and differentiate its normalized density expectation at zero. The same response integrated against a profile corresponds to biasing by that profile. Equation (1) concerns one evolved and one initial density. It does not fix the variance of the evolved current in the quench.

2. **Step response.** For the stationary interface state in the question suppose its mean current $j_{\rm int}(\lambda)$ has $j'_{\rm int}(0)=-vs/2$, and the zero-bias state is $e$. Here is a sufficient Euler prescription. The uniform bias of the initial state changes the conserved density by $s\lambda+o(\lambda)$, by differentiating in finite volume and taking the susceptibility limit (assume differentiability survives). Conservation and homogeneity preserve the mean in the right reservoir. Suppose the right step decomposes equally into the two charge components traveling at $\pm v$, with the Euler interface current differentiable and given by the incoming characteristics. Only the left-moving change arrives from the right, with flux $-v s\lambda/2$. This uses the susceptibility of the preparation, even if the relaxed state has another susceptibility.

All counting derivatives are taken at zero before the large time limit. Noncommuting densities pose no ordering convention at second order because the variance of a sum uses symmetrized covariances.

## 2. A transport identity and a projection inequality

At each fixed $T$ define
$$
D_u(T)=\lim_{X\to\infty}(J(T),Q_{[1,X]})_u.
$$
Applying conservation on $[1,X]$ against a fixed initial $q_y$ and sending $X$ to infinity first gives
$$
(J(T),q_y)_u=\sum_{x\ge1}\big[C_u(x-y,T)-C_u(x-y,0)\big].
$$
The remote current decouples by quasi-locality and clustering. Write $\Delta C_u$ for the difference in brackets. Its sum over the line is zero, by conservation on increasingly large centered intervals. Thus we may take the negative sum over $x\le0$ instead, and for $m\ge1$ obtain
$$
(J(T),Q_{[1,m]})_u=-\sum_{z<0}\min(m,-z)\,\Delta C_u(z).
$$
Absolute spatial moments at fixed time are finite. Sending $m\to\infty$ yields $D_u$ with weight $-z$ inside the sum. Taking either this limit first or $m=\lfloor vT\rfloor$ and applying (1) gives
$$
D_u(T)/T\to -v s_u/2,\qquad
(J(T),Q_{[1,\lfloor vT\rfloor]})_u/T\to -v s_u/2. \tag{2}
$$
Rounding the length in the second test can be avoided by linearly interpolating the last site in the slab, which gives the exact test in (1). For integer rounding as written the error before division by $T$ is $o(T)$. Indeed $\sum_z|C_u(z,T)|=O(\sqrt{1+T})$ by the following argument. Outside a large cone use the exponential tails. Inside, test the sum with the signs of $C_u$. By translation invariance this is a covariance of one bounded evolved density against a signed sum of $O(T)$ initial densities, whose variance is $O(T)$ by initial clustering.

The second cumulant of the interval counting difference after the spatial limit is exactly
$$
L_u(T)=2\operatorname{Var}_u J(T)+4D_u(T). \tag{3}
$$
The two cuts decouple at fixed time and reflection makes the two mixed terms equal after including the minus sign on $J_X$. Stationarity gives $L_e(T)=0$, hence
$\operatorname{Var}_e J(T)/T\to vc$.
On the proposed interface side, twice the logarithm in the $\lambda$-dependent stationary state has second derivative
$$
R(T)=2\operatorname{Var}_e J(T)+4T j'_{\rm int}(0),\qquad R(T)/T\to 2v(c-s). \tag{4}
$$
The derivative of the **state** already contributes at this order through the mean. Comparing (3) and (4) reduces the discrepancy to twice the difference of the current variances up to $o(T)$.

Use $m=\lfloor vT\rfloor$ and $A=Q_{[1-m,0]}-Q_{[1,m]}$. The two adjacent slabs have bounded cross covariance by summability with a first moment. Thus
$$
\operatorname{Var}_0 A=2svT+o(T),\qquad
(J(T),A)_0=svT+o(T)
$$
by (2) and reflection. Cauchy–Schwarz now gives
$$
\liminf_T\frac{\operatorname{Var}_0 J(T)}T\ge vs/2,\qquad
\liminf_T\frac{L_0(T)-R(T)}T\ge v(s-2c). \tag{5}
$$
More precisely, the last difference divided by $T$ equals $v(s-2c)+2\operatorname{Var}_0(J(T)-A/2)/T+o(1)$. Equality of second cumulants at $s=2c$ therefore requires **sublinear variance** of that residual. When $s<2c$ the required residual variance density is positive.

**Odd partner.** Suppose there is a local odd density $b$ with integrated initial susceptibility $r>0$ and response
$$
\sum_z f(z/T)(q_z(T),b_0)_0\to
\tfrac r2[f(v)-f(-v)].
$$
Here $b_0$ is the operator at site zero. This normalization corresponds to characteristic densities $(q\pm b)/2$ and the two directions have opposite odd components. Using the same right-slab identity gives $(J(T),\sum_{i=1}^m b_i)_0/T\to vr/2$. Reflection gives the same sign on the left. For $B=\sum_{i=1-m}^{m} b_i$, $\operatorname{Var}_0 B/T\to 2vr$ and $(A,B)_0/T\to0$ because the same-block integrated mixed susceptibility vanishes by parity, with boundary terms bounded. Projection onto $(A+B)/2$ now gives the promised stronger bound by expanding $\operatorname{Var}_0(J(T)-(A+B)/2)\ge0$.

## 3. Fixed-density pure preparations with large susceptibility

Here is why the restriction $s\le2c$ is substantive. Suppose two orthogonal site vectors labeled $0,1$ produce uniform product states with distinct mean densities $e_0<e_1$ for the given finite-range $q$. Assume reflection acts by reversing sites on these vectors. For $0<p<1$, $0<\epsilon<1$, set
$$
\pi=(1-p,p),\qquad P_{ij}=(1-\epsilon)\delta_{ij}+\epsilon\pi_j,\qquad
A^i=|i\rangle\langle r_i|,\qquad (r_i)_j=\sqrt{P_{ij}}.
$$
Set other physical matrices to zero. The periodic MPS amplitude is proportional to $\prod_j\sqrt{P_{i_j i_{j+1}}}$. Detailed balance gives reflection symmetry. Products of two matrices span all virtual matrices since $P_{ij}>0$ and $r_0,r_1$ are independent. Hence the infinite MPS is pure and clustering by the [normal MPS theorem](https://arxiv.org/abs/2011.12127).

In detail, the transfer $E(X)=\sum_i A^i X A^{i\dagger}$ is unital with left fixed density $\sum_i\pi_i |r_i\rangle\langle r_i|$. Its output is diagonal, and on diagonal inputs it acts by $P$. For two local densities separated by $g\ge1$ unoccupied transfer steps the connected expectation thus equals $B(\epsilon,p)(1-\epsilon)^{g-1}$, with $B$ the covariance at gap one. At $\epsilon=0$ the tensors project onto the two labels. The one-point mean and the gap-one covariance tend respectively to
$$
(1-p)e_0+p e_1,\qquad p(1-p)(e_1-e_0)^2,
$$
by continuity of finite contractions, uniformly for $p$ in interior compact subsets. Fix any target strictly between $e_0,e_1$. Continuity brackets a $p_\epsilon$ attaining that mean with $p_\epsilon\to p_*$, the corresponding limiting mixture weight. Summing the geometric tail on both sides gives
$$
\epsilon\,s(\epsilon,p_\epsilon)\longrightarrow 2p_*(1-p_*)(e_1-e_0)^2.
$$
Every preparation has fixed finite correlation length before the time limit. No joint scaling with the quench time is required.

Consequently, if a Hamiltonian has the stated two-mode response for this family, including the step response, and the stationary susceptibility stays bounded at that density, the proposed identity fails for all sufficiently small fixed $\epsilon$. This is conditional. Fixing the even density need not specify all conserved densities, and relaxation or the two-peak hypothesis might fail on these preparations.

## 4. Independent controls and scope

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [static test](check.py) uses $(ZI+IZ+XX)/2$ with $Z=\operatorname{diag}(-1,1)$ as a non-diagonal example of $q$. At zero mean the predicted limit of $\epsilon s$ is 2. This tests the preparation lemma only.

A second check illustrates why an apparently conventional two-mode response can miss a variance term. This comparison is a **classical stochastic update**. On each step let a right field become the average of its old values at $i,i-1$ plus $\sqrt{c/8}(\eta_{i-1}-\eta_i)$ with fresh independent standard normals. Reflect the rule with independent noise for the left field. Their sum is the charge. Both start at half the same centered iid Gaussian charge of variance $s$. Each mode travels at speed magnitude $1/2$ and broadens diffusively. Independent white fields of variance $c/2$ each are stationary by the Fourier recursion. In that recursion the multiplier is $(1+e^{\mp ik})/2$ and the noise power is $c|1-e^{ik}|^2/8$. The initial excess in each diagonal covariance is advected by the squared modulus of the multiplier and the cross covariance by its square. They decay locally.

At time $T$ the charge covariance has a local term $c\delta_0$, a centered $\operatorname{Bin}(2T,1/2)-T$ kernel of weight $s/2-c$, and two reflected $\operatorname{Bin}(2T,1/2)$ kernels each of weight $s/4$. Its mass remains $s$. For an interval longer than $2T$ the variance change is minus the absolute first moment, hence $L_0(T)/T\to-s/2$. The bias shifts both right-reservoir fields by $s\lambda/2$. The interface receives only its left mover from this reservoir, so $j'_{\rm int}=-s/4$. Stationary current variance per time tends to $c/2$ by the same slab identity. Thus $R(T)/T\to c-s$ and the gap saturates (5). See [output](check_output.txt) for a Fourier iteration with $s=5,c=1$.

[Horvath, Doyon and Ruggiero, Eqs. (6)–(9)](https://arxiv.org/pdf/2411.14406) describe the two-reservoir prediction and the special doubling in integrable quenches. [Their hydrodynamic treatment](https://arxiv.org/pdf/2507.05954) further discusses conditions on initial fluctuations. [Bertini et al.](https://arxiv.org/pdf/2212.06188) treat charge statistics via space-time duality including integrable examples. The test here uses neither integrability nor a quasiparticle pair prescription. It isolates a second-order requirement before testing any proposed higher-order identity. A microscopic nonintegrable example satisfying the response hypotheses and violating the susceptibility restriction remains to be found.

[Research log](log.md)
