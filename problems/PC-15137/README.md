# A uniform subsystem entropy principle as the bath volume grows

Partial result for [PC-15137](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15137)

Feng-Yuan Kuang, Huazhong University of Science and Technology

Consider a finite system $A$ coupled arbitrarily strongly through a bounded local term to a growing spin reservoir. If the **bare** bath Gibbs states have a local limit, I obtain trial energy and entropy functionals converging uniformly on the entire subsystem state space, including its boundary. Trial evaluation uses scalar partition functions with local sources. It needs no prescribed reduced equilibrium state, mean-force Hamiltonian or inner optimization over joint states.

I give two precise energy conventions.

* For general bounded finite-range quantum spin baths the energy counts the system and interaction, and the entropy charges the disturbance of the reservoir by a relative entropy. Only convergence of the bare local state at the specified temperature is assumed.
* For an interacting exterior with a finite conserved interface and differentiable limiting sector weights I also prove uniform convergence of the usual **total energy and entropy minus the bare bath values**. An Ising exterior attached to a noncommuting quantum end spin is an example.

[Trushechkin et al.](https://arxiv.org/abs/2110.01671) motivate the question. See also [González et al.](https://arxiv.org/abs/2506.02888) and [McCaul](https://arxiv.org/abs/2602.13146). [Titov, #2800](https://github.com/OpenRSI-Foundation/physics-commons/issues/2800) gives a finite-bath constrained-state identification, replica and continuation constructions, conditioning bounds and a sequential spectral cutoff argument. I use the same constrained-state identification. The new steps are a uniform scalar-source approximation, a passage from bare local convergence to perturbed scalar pressures, and the two growing-volume statements above.

## 1. Prescription using scalar thermodynamic data

Take $d=\dim A$, inverse temperature $\beta>0$, and $H_\Lambda=I\otimes H_{B,\Lambda}+K$ with $K=H_A\otimes I+V$ supported on $A$ and a fixed bath region, of norm $k$. In the first theorem $H_{B,\Lambda}$ is the restriction of a uniformly bounded finite-range spin interaction on a fixed-dimensional lattice, with uniformly bounded site dimensions and ordinary expanding boxes. Assume convergence of expectations of every fixed local observable in $g_\Lambda=e^{-\beta H_{B,\Lambda}}/Z_{B,\Lambda}$. This allows a selected phase. In the formulas below $\beta$ stays fixed while $t$ is an auxiliary source strength near $\beta$.

Use the scalar function

$$
\psi_\Lambda(t,X)=\log
\frac{\operatorname{Tr}\exp(-\beta I\otimes H_{B,\Lambda}-tK+X\otimes I)}
{Z_{B,\Lambda}},
$$

where $X$ is Hermitian on $A$. Choose any finite operator-norm $1/R$-net of the Hermitian ball of radius $R$ for integers $R\ge1$. For trial density $\rho$ put

$$
p_{\Lambda,t}(\rho)=\lim_{R\to\infty}
\max_{X\ {\rm in\ net}}\{\operatorname{Tr}\rho X-\psi_\Lambda(t,X)\}.
\tag{1}
$$

The finite maximum is over a known list of local source readings. The same formula with the limiting scalar $\psi$ defines $p_t$. Set

$$
U(\rho)=\left.\partial_t p_t(\rho)\right|_{t=\beta},\qquad
\mathcal S(\rho)=\beta U(\rho)-p_\beta(\rho),\qquad
u_*=-\partial_t\psi(\beta,0).
\tag{2}
$$

The last derivative is in the first argument. Finite differences suffice. Define the analogous functions in each box. The maximum of $\mathcal S$ subject to $U=u_*$ is the unique limiting reduced Gibbs state $\rho_*$. In fact

$$
p_\beta(\rho)-p_\beta(\rho_*)\ge\tfrac12\|\rho-\rho_*\|_1^2 .
\tag{3}
$$

## 2. Finite-volume identification and a uniform error bound

Suppress the box index. For proof only consider, at fixed marginal $\omega_A=\rho$,

$$
\Phi_t(\omega)=t\operatorname{Tr}K\omega-S(A|B)_\omega+D(\omega_B\Vert g)
=t\operatorname{Tr}K\omega-S(\omega)-\operatorname{Tr}\omega_B\log g .
$$

Its minimum $p^c_t(\rho)$ exists by compactness and is unique by strict convexity in the joint state. The Gibbs variational principle, obtained by subtracting the relative entropy to the sourced Gibbs state, gives $\psi(t,X)=\max_\sigma(\operatorname{Tr}\sigma X-p^c_t(\sigma))$. The function $p^c_t$ is convex and lower semicontinuous by mixing and compactness. Moreover it is between $-|t|k-\log d$ and $|t|k$ by conditional entropy and a product trial.

Here is a dimension-independent continuity estimate, using the repair argument of [#2800](https://github.com/OpenRSI-Foundation/physics-commons/issues/2800). If $\omega_A=\sigma$, $\delta=\|\sigma-\rho\|_1/2$, put $M=\rho+(\sigma-\rho)_+=\sigma+(\rho-\sigma)_+$ and $T=\sqrt\rho M^{-1/2}$ on its support. Then $T^*T\le I$, $T\sigma T^*\le\rho$ and $q=\operatorname{Tr}(\rho-T\sigma T^*)\le\delta$. Apply the channel

$$
Y\mapsto TYT^*+\operatorname{Tr}[(I-T^*T)Y]\,(\rho-T\sigma T^*)/q
$$

on $A$, using an arbitrary replacement state if $q=0$. This changes the marginal to $\rho$ and leaves the bath marginal unchanged. The distance in half trace norm is at most $e=\min(1,\sqrt\delta+\delta/2)$. Indeed
$\|(I-T)\sqrt\sigma\|_2\le\|(I-T)\sqrt M\|_2=\|\sqrt M-\sqrt\rho\|_2\le\sqrt\delta$
by square-root monotonicity and the Hilbert–Schmidt norm identity. Expanding the difference of the two joint states before the replacement term and using trace Cauchy costs at most twice this quantity in trace norm. Replacement costs $q$.

Applying [Winter's conditional entropy bound](https://arxiv.org/abs/1507.07775) to this repair in both directions gives

$$
|p^c_t(\rho)-p^c_t(\sigma)|\le
w_t(\delta)=2e(|t|k+\log d)+(1+e)h_2(e/(1+e)),
$$

where $h_2$ is binary entropy in nats. For the full radius-$R$ ball, convex minimax applied to $p^c_t(\sigma)+\operatorname{Tr}(\rho-\sigma)X$ gives the truncated value $\min_\sigma[p^c_t(\sigma)+R\|\rho-\sigma\|_1]$. Its minimizing distance is at most $(2|t|k+\log d)/R$ by the range bound. The objective in (1) is 2-Lipschitz in $X$ by the variational formula. Thus the net maximum underestimates $p^c_t$ by at most

$$
2/R+w_t\left(\min\left(1,\frac{2|t|k+\log d}{2R}\right)\right).
\tag{4}
$$

This proves $p_t=p^c_t$ in finite volume with an error uniform over all volumes and all ranks. The grids can be large. No computational efficiency is claimed.

Let $\omega_t$ denote the constrained minimizer. For every other feasible $\eta$,

$$
\Phi_t(\eta)-\Phi_t(\omega_t)\ge\tfrac12\|\eta-\omega_t\|_1^2 .
$$

Indeed the Jensen deficit of $-S$ along their mixture of weights $s,1-s$ is the weighted sum of relative entropies to the mixture, hence at least $s(1-s)\|\eta-\omega_t\|_1^2/2$ by quantum Pinsker. Use minimality and send the weight of $\eta$ to zero. Comparing the two minimizers at $t,t'$ in both directions gives $\|\omega_t-\omega_{t'}\|_1\le k|t-t'|$. The ordinary difference quotient squeezed between their interaction readings therefore yields

$$
\partial_t p_t=\operatorname{Tr}K\omega_t,\qquad
|\partial_t p_t-\partial_{t'}p_{t'}|\le k^2|t-t'|.
\tag{5}
$$

This is uniform even on rank-deficient faces. The entropy in (2) is consequently $S(A|B)_{\omega_\beta}-D((\omega_\beta)_B\Vert g)$. It subtracts the dimensionless nonequilibrium free-energy cost of disturbing the bare reservoir from the conditional entropy. This convention is temperature dependent and the entropy can be negative. At zero interaction it reduces to the ordinary subsystem von Neumann entropy, with bare system energy.

At $t=\beta$ the unconstrained minimizer is the physical joint Gibbs state and its energy reading is $-\partial_t\psi_\Lambda(\beta,0)$. Subtracting the unconstrained minimum gives a joint relative entropy. Pinsker and partial-trace contraction imply (3) at finite volume.

## 3. From the bare bath limit to the coupled trial functions

It remains to justify the scalar inputs in (1) in growing physical volume. Write $\tau_\Lambda=I/d\otimes g_\Lambda$ and $W=X\otimes I-tK$. The exponential perturbation expansion of $\operatorname{Tr}\exp(\log\tau_\Lambda+W)$ integrates expressions

$$
\operatorname{Tr}\tau_\Lambda^{s_0} W\tau_\Lambda^{s_1} W\cdots W\tau_\Lambda^{s_n},
\qquad s_i\ge0,\quad\sum_i s_i=1 .
$$

The term with $n$ insertions is bounded in magnitude by $\|W\|^n/n!$ after integration, by Schatten Hölder and the simplex volume. The log of the sum plus $\log d$ is $\psi_\Lambda$. The sum lies between $e^{-\|W\|}$ and $e^{\|W\|}$ by the variational formula.

For a simplex point with $0<s_0<1$, set $a_i=s_i/(1-s_0)$ for $i\ge1$. Replace the exponents by $1-z,za_1,\ldots,za_n$. In the strip $0\le\Re z\le1$ the resulting analytic trace is bounded by $\|W\|^n$ by the same inequality. On $\Re z=0$ all imaginary powers combine by conjugation into products of real-time translates of local observables evaluated in $\tau_\Lambda$. The scalar parts of $\log\tau_\Lambda$ cancel. These expectations converge locally uniformly in the imaginary coordinate. Indeed, the finite-range quantum spin dynamics converges in operator norm on local observables uniformly on bounded real-time intervals by the thermodynamic-limit theorem reviewed by [Nachtergaele and Sims](https://arxiv.org/abs/1004.2086). Approximation by observables in a fixed box, followed by bare local convergence and compactness of the real-time interval, gives the assertion.

Apply the three-lines inequality to the difference for two volumes multiplied by $e^{z^2}$. On the left boundary the supremum tends to zero because of Gaussian damping, and on the right it is uniformly bounded. Hence the traces are Cauchy at $z=1-s_0$. This suffices almost everywhere in each simplex. Dominated convergence proves existence of $\psi(t,X)$ for every fixed pair. On compact source sets convergence is uniform by the variational Lipschitz bound $\|\Delta X\|+k|\Delta t|$.

By (4) this implies uniform convergence of $p_{\Lambda,t}$ on the whole subsystem state space times any compact $t$ interval. A difference quotient with step $h$ approximates the derivative in (5) to within $k^2|h|/2$, uniformly. First choose $h$, then take large boxes. This proves uniform convergence of the derivatives and differentiability of the limit, hence uniform convergence of **both** functions in (2). The same argument for the unrestricted minimization gives the calibration derivative. Compactness and the finite-volume gap give a unique limiting minimizer, convergence of the physical reduced states and (3). The limiting functions are continuous by (4) and the uniform difference quotient estimate. In particular the minimizing state lies on $U=u_*$, and (3) is the entropy gap on that constraint.

## 4. Conventional excess energy at a conserved interface

Here is a second application where the full bare-bath subtraction also passes to infinite volume. Let a fixed finite quantum core $C$ be part of the bath. The exterior has mutually orthogonal conserved sectors $s$ from a fixed finite alphabet. On sector $s$ the bare Hamiltonian is the sum of an exterior Hamiltonian $B_{\Lambda,s}$ and a core Hamiltonian $H_C(s)$ on separate factors. $K$ acts on $A,C$ and can fail to commute with $H_C(s)$. Put

$$
w_{\Lambda,s}(\beta)=
\operatorname{Tr} e^{-\beta B_{\Lambda,s}}\Big/\sum_j\operatorname{Tr} e^{-\beta B_{\Lambda,j}}.
$$

Assume these weights and their first derivatives converge locally uniformly near the specified inverse temperature, with positive limiting weights. In (1) set $t=\beta$ throughout and differentiate this time with respect to the **physical** $\beta$, including the bare bath. Use

$$
U^{\rm ex}=\frac{d}{d\beta}p_{\beta}(\rho),\qquad
\mathcal S^{\rm ex}=\beta U^{\rm ex}-p_\beta,\qquad
u_*^{\rm ex}=-\frac{d}{d\beta}\psi(\beta,0).
$$

In finite volume these are exactly the controlled joint energy and entropy minus the bare bath readings by differentiating the constrained functional at its unique minimizer. They converge uniformly in the trial state under the sector assumption.

To see this, dephase the conserved sectors of a trial extension, which leaves energy and the required marginal unchanged and cannot decrease entropy. Within a sector the exterior can be replaced by its independent Gibbs state by subadditivity and the Gibbs variational principle. Thus the constrained functional on the finite direct sum of $AC$ spaces is

$$
-S(\gamma)+\sum_s\operatorname{Tr}\gamma_s
[\beta(H_C(s)+K)-\log w_{\Lambda,s}]
+\log\sum_s w_{\Lambda,s}\operatorname{Tr}_C e^{-\beta H_C(s)}
$$

with block masses included in $\gamma_s$ and $\sum_s\operatorname{Tr}_C\gamma_s=\rho$. Its coefficients and their derivatives converge uniformly. The same strong convexity argument as (5) bounds the trace distance between minimizers in any two boxes by the operator norm of their linear coefficient difference. The derivative formula follows by sandwiching differences at the respective minimizers. This proves uniform convergence, including derivatives, with the same proof for the calibration. Equation (3) again proves unique maximization. All evaluations can still use the scalar prescription. The constrained minimizers only identify it.

For a concrete example take a classical Ising chain of length $n$ with energy $-J\sum s_i s_{i+1}-h\sum s_i$ in the exterior and $s=s_1$. Its sector weights are proportional to $e^{\beta h s}(T^{n-1}\mathbf1)_s$ with $T_{ss'}=e^{\beta(Jss'+hs')}$. The positive two-by-two matrix has a simple dominant eigenvalue separated in modulus locally uniformly. Factoring out its common power gives convergence with first derivatives by the spectral decomposition (the derivative of the decaying eigenvalue ratio to power $n$ is exponentially small). The numerical illustration uses $J=0.8,h=0.22$, a qubit core with $H_C(s)=0.71X+0.33sZ$ and

$$
K=0.45Z\otimes I+0.77X\otimes Z+0.31Z\otimes X
$$

where $X,Z$ are Pauli matrices. At $\beta=1.3$, trial spectrum $(0.7,0.3)$ in the $Z$ basis, the limiting local and conventional energies are approximately $-0.433479$ and $-0.327969$. Their distinction matters.

[check.py](check.py) uses a scalar-source response root on the two real Pauli directions (the imaginary response vanishes by reality) and centered differences for this full-rank example. See [output](check_output.txt) and [record](log.md). General conventional excess-energy convergence without additional thermal response control, and unbounded local interactions, are outside these theorems.

## Reproduce the checks

From this folder run `python -B -X utf8 check.py` using Python 3 with numpy, scipy. Compare with [check_output.txt](check_output.txt).
