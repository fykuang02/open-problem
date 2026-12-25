# PC-90651 | Both canonical costs vanish, and the density has no plateaus in a vacuum-threshold interval

**Partial result for [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090651/).** I use finite $t,U,W>0$, two dimensions, iid uniform site energies and the full on-site Fock space. On the explicit open region
$$
 -W<\mu+4t<W \tag{1}
$$
the thermodynamic grand energy is deterministic and continuously differentiable in $\mu$. The density is positive, continuous and strictly increasing. The selected density converges almost surely. In addition the gap in the question satisfies
$$
 0\le\Delta_L\le C\exp(-c\sqrt{\log L})
 \quad\text{eventually almost surely}. \tag{2}
$$
The twist derivative exists in the prescribed sector. A uniform upper bound on the stiffness is given at the end. I do **not** prove exponential decay of the one-body matrix, vanishing stiffness or a continuous strictly positive compressibility. Strict increase alone would not give the latter.

## 1. Local bounds and existence of the limit

Write $K$ for the zero-twist Hamiltonian minus $\mu\sum_x n_x$, on any finite piece with maximum degree four, including a torus or a graph obtained by deleting bonds. Write $G$ for its lowest energy over all particle numbers. The kinetic form is bounded below by $-4t\sum_x n_x$, so in a graph of $V$ sites at number $N$ we have
$$
 K\ge U N^2/(2V)-(U/2+\mu+W+4t)N .
$$
Thus minimizers exist and on compact parameter sets with $U$ bounded below we need only $O(V)$ sectors. Use any minimizing number state in the sense of definite total number, with mean occupancies $\rho_x$ and $u_x=\sqrt{\rho_x}$. Write $d_+$ and $d_-$ for the grand energies of the adjacent number sectors minus $G$, omitting removal for the vacuum. They are nonnegative and their sum is the requested canonical gap at positive number.

Testing removal by $b_x$ gives
$$
 d_-\rho_x\le\langle b_x^\dagger[K,b_x]\rangle
 =-(\eta_x-\mu)\rho_x-U\langle n_x(n_x-1)\rangle
 +t\sum_{y\sim x}\langle b_x^\dagger b_y\rangle .
$$
Use Cauchy–Schwarz on the last term, taking the real part. At a density maximum Jensen gives $\rho_x\le M=1+(\mu+W+4t)_+/U$. Everywhere,
$$
 (\eta_x-\mu+d_-)u_x\le t\sum_{y\sim x}u_y . \tag{3}
$$
For the vacuum use $u=0$ and $d_-=0$ in this inequality only. For a normalized single-particle wave $f$ the double commutator with $b(f)$ gives
$$
 d_+\le \langle[b(f),[K,b^\dagger(f)]]\rangle
 =\langle f,(-t\,{\rm Adj}+\eta-\mu+2U\rho) f\rangle . \tag{4}
$$
Indeed the double commutator is the sum of two nonnegative excitation forms and $\|b^\dagger(f)\psi\|^2\ge1$. All tests are in finite number sectors.

Changing one on-site field changes $G$ by at most $M$ times its change by testing the two minimizers. Deleting a bond costs at most $2tM$ by the same argument. Tile a large square torus by fixed side-$b$ boxes with isolated leftover sites. The difference from the sum of their ground energies is $O(L^2/b+bL)$ by bond deletion, and each leftover site contributes $O(1)$. Hence the limsup and liminf of $\mathbb E G/L^2$ differ by at most $C/b$ for every $b$. The limit $e$ is concave in $\mu$. Bounded differences for iid fields give deviations beyond any fixed tolerance of order $e^{-c L^2}$ in probability. This proves almost sure convergence, simultaneously in $\mu$ by a countable dense set and the local Lipschitz bound. At each differentiability point, $N_L/L^2\to-e'(\mu)$ for every minimizing selection by the concave difference quotients.

## 2. Rounding in the unbounded model

Here are details adapting the boundary-fluctuation argument of [Aizenman, Greenblatt and Lebowitz](https://arxiv.org/pdf/1104.3515). Their finite-dimensional local setup does not directly supply the Fock-space conclusion. The uniform estimates above suffice at zero temperature.

Suppose $-e'(\mu+)+e'(\mu-)>0$. Take $h\downarrow0$ with $\mu\pm h$ differentiability points. For each finite set $A$ of the infinite lattice take the conditional expectation of
$$
 G_L(\mu+h)-G_L(\mu-h)
$$
given the fields on $A$, and subtract its unconditional expectation. Embed fixed sets in large tori. These functions are uniformly Lipschitz in each field with constant $2M_*$ using a common bound near $\mu$. They have absolute value at most
$$
 C|\partial A|+C h|A| ,
$$
where $\partial A$ counts crossing bonds. Indeed after cutting those bonds only the inside energy difference survives centering, and its absolute size before centering is at most $2hM_*|A|$. Choose a diagonal sequence of large $L$ and small $h$ along which both mean densities at $\mu\pm h$ approach their limiting one-sided values. By compactness on each finite cube of fields and extraction take uniform limits $F_A$ for all finite sets. They are centered, translation covariant, satisfy $\mathbb E[F_B\mid\eta_A]=F_A$ for $A\subset B$, and
$$
 |F_A|\le C|\partial A|.
$$

The one-site limit is nonconstant. For the one-site function before passage to the limit, the endpoint difference between $W$ and $-W$ divided by $2W$ equals the difference of the two mean densities. Indeed the integrated field derivative is the mean local occupation difference by the variational principle, uniform disorder and translation invariance. More explicitly the energy at fixed other fields is Lipschitz, and wherever differentiable every minimizing state gives the same site expectation as derivative. Thus the limit endpoint difference is nonzero by the assumed jump.

For clarity, let $P_x$ be the lexicographic past of $x$ and $Y_x(A)=F_{A\cup\{x\}}-F_A$ for finite $A\subset P_x$. These differences are bounded by $4WM_*$ by the one-coordinate Lipschitz bound and centering conditionally on $A$. They have conditional mean zero given the full past. Along increasing past boxes they form an $L^2$-bounded martingale in the fields including $x$, by consistency and independence. Its limit $Y_x$ has variance at least $\mathbb E F_{\{x\}}^2>0$, and $Y_x(A)$ is its conditional expectation on $A\cup\{x\}$. All these differences at distinct sites are orthogonal by past centering.

For a square $\Lambda$ of side $b$, telescoping in lexicographic order gives $F_\Lambda=\sum_{x\in\Lambda}Y_x(P_x\cap\Lambda)$. Replace each summand by its past-box approximation of radius $R$. Divided by $b$, the $L^2$ error in this replacement is at most
$$
 \|Y_0-Y_0(P_0\cap[-R,R]^2)\|_2+O(\sqrt{R/b})
$$
by orthogonality, conditional projection and counting the boundary. At fixed $R$ the replacements are a stationary finite-range dependent field. Their sum divided by $b$ converges in law to a centered Gaussian of variance their one-site variance. Indeed retain disjoint squares of side $\lfloor b^{1/3}\rfloor$ with corridors wider than $2R$. The omitted variance is negligible by orthogonality, the retained blocks are independent and their maximal absolute normalized contribution is $O(b^{-1/3})$, giving the elementary independent-array central limit theorem. Letting $R\to\infty$ gives a nondegenerate Gaussian limit for $F_\Lambda/b$. But the boundary bound gives uniformly bounded support. This contradiction proves differentiability at every $\mu$, hence continuity of the derivative by concavity.

## 3. Tunable islands give both adjacent-sector bounds

Fix a point of (1), and measure energies in fixed units. For small $\delta>0$ use an inner square $I=[-R,R]^2$ inside $[-2R,2R]^2$, with $R=\lceil A\log(1/\delta)\rceil$. Choose a fixed square core $C$ about the center, independent of $\delta$. Require every field outside $C$ in the outer square to be in a fixed interval strictly between $\mu+4t$ and $W$, so $\eta_x-\mu\ge4t+g$ there for some fixed $g>0$. In addition require that the lowest Dirichlet energy $\lambda$ of
$$
 B_I=-t\,{\rm Adj}_I+\eta-\mu
$$
belong to $[\delta,2\delta]$ (plus patch) or $[-2\delta,-\delta]$ (minus patch).

**Probability of either type.** Take $-W<v_\ell<\mu+4t<v_h<W$. For a sufficiently large *fixed* $C$, putting all core fields near $v_\ell$ gives $\lambda<-c_0$ uniformly in the annulus, by testing a one-particle Dirichlet sine wave on $C$. Indeed the Dirichlet hopping ground energy on a side-$m$ square is $-4t\cos(\pi/(m+1))$. Core fields near $v_h$ give $\lambda>c_0$ by the hopping lower bound, decreasing $c_0>0$ as necessary. Parametrize the core by its first field $v$ and the differences of all others from $v$. Restrict the differences to a sufficiently small fixed cube and let $v$ run from $v_\ell$ to $v_h$, keeping the whole parameter box within the disorder support. This change of variables has unit Jacobian. For each fixed choice of differences and annulus, $\lambda(v)$ is nondecreasing and 1-Lipschitz by the variational principle. It crosses each target interval, spending length at least $\delta$ within it. The iid uniform law thus gives each type probability at least
$$
 c_1\delta\exp(-c_2 R^2).                                      \tag{5}
$$

**Depletion when the removal test is coercive.** On the annulus (3) implies $u_x\le a\max_{y\sim x}u_y$ with $a=4t/(4t+g)<1$. At the inner square's exterior neighbors this can be iterated at least $\lfloor R/2\rfloor$ times for sufficiently large $R$, giving $u_x\le\sqrt M\,a^{\lfloor R/2\rfloor}$. Inside $I$ inequality (3) says componentwise
$$
 (B_I+d_-)u_I\le f,\qquad f_x=t\sum_{y\sim x,\ y\notin I}u_y .
$$
If $\lambda+d_-\ge\delta$, multiply by the nonnegative vector $u_I$ and sum. It follows that
$$
 \delta\|u_I\|_2\le\|f\|_2\le C_3\sqrt R\,a^{\lfloor R/2\rfloor},
 \qquad \sum_{x\in I}\rho_x\le\delta^4                           \tag{6}
$$
for $A$ sufficiently large. The density bound in (6) is automatic for the vacuum.

On a plus patch (6) always holds. Apply (4) with the normalized one-particle Dirichlet ground mode on $I$ extended by zero. It gives $d_+\le2\delta+2U\delta^4\le3\delta$. On a minus patch, either a vacuum or $d_-\ge3\delta$ would imply the density bound (6), and hence
$$
 0\le d_+\le-\delta+2U\delta^4<0.
$$
Thus when both patches are present, the selected number is positive and $\Delta_L\le6\delta$. These are the actual adjacent sectors even when another sector ties for the minimum.

Take $\delta=\exp(-c\sqrt{\log L})$ with fixed $c>0$ sufficiently small. By (5) each type occurs with probability at least $L^{-1}$ in an individual test square eventually. At least $c_4L^2/R^2$ disjoint test squares fit on the torus, so absence of either type is summably unlikely. Borel–Cantelli proves (2) under the specified coupling, without independence between sizes.

## 4. No plateau

For each fixed $\mu$ in (1) the density is positive. A fixed side box with all fields sufficiently near $-W$ has a one-particle Dirichlet wave with strictly negative grand energy since $\mu>-W-4t$. Put one particle in each successful disjoint box and take the vacuum elsewhere. The product has zero mean hopping between boxes. The expected energy per site is bounded strictly below zero by a fixed amount, whereas $G_L\ge-(4t+W+\mu)N_L$. Pass to the limit.

For small fixed $h>0$ test disjoint squares for plus patches at $\delta=h/4$. At chemical potential $\mu+h$ the original minimizing state gives a trial of energy $G_L-hN_L$. Replace all successful inner squares $I$ by their respective one-particle Dirichlet states, retaining the reduced state on the rest and taking a tensor product. Their new internal grand energy per square is $\lambda-h\le-h/2$. The old internal grand energy at $\mu$ was nonnegative since $B_I\ge0$ and the interaction is repulsive, so at $\mu+h$ it was at least $-h\delta^4$ by (6). The absolute crossing energy lost per square is at most $C\sqrt R\|u_I\|_2\sqrt M=O(\sqrt R\,\delta^2)$ by Cauchy–Schwarz. The new crossing expectations vanish. These errors are $o(h)$. The grand variational principle improves the original trial by at least $h/4$ per successful square. Taking expectations, using (5) and passing to the limit gives, for suitable constants,
$$
 e(\mu)-h\,n(\mu)-e(\mu+h)
 \ \ge\ c_5 h^2\exp[-c_6\log^2(1/h)],\qquad n=-e'.                \tag{7}
$$
Here the inverse square of the test-square side in the packing density has been absorbed in the exponential. By concavity the left side is at most $h[n(\mu+h)-n(\mu)]$. This excludes any constant-density subinterval of (1) but does not give a strictly positive derivative.

## 5. Twist and limitations

In a nonempty fixed sector at zero twist the hopping graph is connected and its off-diagonal entries are nonpositive. Perron–Frobenius gives simplicity, hence analytic perturbation gives the specified derivative even at a grand-canonical tie. Taking coefficient moduli gives the diamagnetic minimum at zero. Testing with the zero-twist vector yields $0\le D_L\le 2t M$. The vacuum is constant. Exponential decay of the unperturbed one-body matrix alone would not justify replacing the twisted variational problem by a sum of winding one-body matrix elements. A separate bound on the twist response is still needed.

The rare-region picture in [Gurarie et al.](https://arxiv.org/abs/0909.4593) provides context for the gap question. The arguments above prove neither insulating order nor existence or exclusion of the full open region in the problem.

Run `python -I -B check.py` with NumPy and SciPy. The [finite checks](output.txt) test (3), (4) on a small graph including all potentially minimizing number sectors and test the tunable Dirichlet energy and coercive bound (6).
