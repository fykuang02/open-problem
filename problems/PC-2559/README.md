# PC-2559 · An all-orders free-end expansion for the quartic chain

[Physics Commons problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002559/)

**Partial result.** This concerns the temperature dependence of the proposed boundary work. It applies to the actual equilibrium autocorrelation in the question. I do not prove the stationary hydrodynamic limit, the boundary local equilibrium hypothesis or a constitutive law in the bulk.

Write $k=k_0>0$ and let $\gamma>0$ be the *individual* momentum flip rate. Label the free end 0, increasing into the system. Set $(Dq)_i=q_{i+1}-q_i$, $K=k+D^*D$ on the half-line. Write $F(s)=\sum f_m e^{2\pi i m s}$ with $f_0=0$, $\omega_m=2\pi m/\theta$, and $z=i\omega$. Define
$$
 G=(K+z^2+2\gamma z)^{-1},\qquad
 V=\operatorname{diag}(DK^{-1}D^*).
$$
Here $\operatorname{diag}$ retains the diagonal as an operator. For every fixed integer $h\ge0$ the scaled free-end transform
$$
 B_T(z)=\int_0^\infty e^{-zt}\langle p_0(0)p_0(t)\rangle_T\,dt/T
       =\sum_{j=0}^h T^j b_j(z)+O_h(T^{h+1})
$$
has an expansion uniform in $|\omega|\ge\omega_*>0$, with exponentially accurate finite free-chain approximations for each coefficient. The same expansion holds for $W(T)$ by taking $\sum_{m\ne0}|f_m|^2\operatorname{Re}$ at $z=i\omega_m$. In particular
$$
 b_0=zG_{00},\qquad b_1=-3z(GD^*VDG)_{00}.
$$
There is no conjugation in this second formula. The harmonic stretch variance is evaluated at each **boundary-dependent** bond. This is an asymptotic expansion, with no assertion of series convergence.

The prior [Kangqiao Liu, #2049](https://github.com/OpenRSI-Foundation/physics-commons/issues/2049) obtains the first bulk correction, a conditional driven result and the equilibrium absorption bounds. I use the parity estimate and the identification of the half-line equilibrium integral in its [boundary supplement](https://github.com/KangqiaoLiu/physics-commons-solutions/blob/7ea1c1d01206554f3ada207656e2cc38d6c3cfe8/PC-2559/submission/BOUNDARY_RESPONSE.md), sections “Upgrade” and “Further upgrade”. Specifically for each $T>0$ finite free-chain equilibrium correlations converge at fixed time to the half-line correlation and the latter is integrable. Only the former is needed for an Abel interpretation. See also [Darshan et al.](https://arxiv.org/abs/2507.11319) for the transport setting. Here is the proof of the temperature expansion, including the underlying uniform estimates.

## Finite-volume reduction

Use sites $0,\ldots,N$ with flips at every site and free ends. Rescale both momenta and positions by dividing by $\sqrt T$, denoting the results by $p,q$ again. The equilibrium law $\mu_T$ has independent standard Gaussian momenta, independent of the position law with potential
$$
 q^TKq/2+T\sum_i(Dq)_i^4/4.
$$
The generator is $L_T=L_0+T B$ with
$$
 L_0=p\cdot\partial_q-(Kq)\cdot\partial_p+S,\qquad
 B=-c(q)\cdot\partial_p,\qquad c=D^*((Dq)^3),
$$
where $S$ sums $\gamma$ times the flip differences. Use $z=\eta+i\omega$, $\eta>0$. In $L^2(\mu_T)$
$$
 \|R_T\|=\|(z-L_T)^{-1}\|\le \gamma^{-1}+|\omega|^{-1}.
$$
Indeed for $u=R_T f$ the real energy identity gives $2\gamma\|u_o\|^2\le\|u\|\|f\|$ by the independent parity projections, $o$ denoting total odd momentum parity. Subtract the imaginary parts of the odd and even equations paired with the corresponding parts of $u$. The Hamiltonian terms have real difference by skew-adjointness and parity exchange. This gives $|\omega|\,|\|u_o\|^2-\|u_e\|^2|\le\|u\|\|f\|$, proving the bound. Finite Hamiltonian transport is unitary by global energy conservation and the flips are bounded in each finite volume. Polynomials are in the domain by energy cutoff. The resolvent identity extends the bound to $\eta=0$.

Set $u_0=R_0p_0$ and $u_j=R_0 B u_{j-1}$. The identity
$$
 B_{T,N}(z)=\sum_{j=0}^h T^j\mu_T(p_0u_j)
       +T^{h+1}\mu_T(p_0R_T B u_h)
$$
follows by telescoping, with $B_{T,N}$ the finite transform. All $u_j$ have degree at most $1+2j$.

## Uniform locality of the recursion

Here are details avoiding any unbounded perturbation assumption on $B$. For a fixed degree bound write polynomials in ordinary monomials, one coefficient per multi-index, with radius the largest site used (zero for constants). Call a family localized if the coefficient sum in absolute value weighted by $e^{a\,\mathrm{radius}}$ is bounded for some $a>0$ uniformly in $N,z$. We can decrease $a$ at each of finitely many steps.

The harmonic resolvent preserves localization. First split into Wick monomials of each degree for the centered Gaussian $\mu_0$. Wick conversion and its inverse only contract variables using covariances bounded by $\max(1,1/k)$ and never increase radius. At degree $d$, the Wick coefficient Euclidean norm and Gaussian function norm are uniformly equivalent. Indeed the latter squared on symmetric tensors is $d!$ times the covariance tensor-power form, with single-slot spectrum in $[\min(1,1/(k+4)),\max(1,1/k)]$, and permutation multiplicities between 1 and $d!$.

Linear Hamiltonian transport and each flip preserve that Gaussian, so act on Wick slots by the linear substitution. Their generator keeps degree and has uniformly bounded absolute row and column sums at fixed degree. Transport moves one slot at most one site and the flip sum multiplies by minus $2\gamma$ times the number of sites of odd momentum multiplicity. Conjugating by $e^{a\,\mathrm{radius}}$ therefore changes this matrix by $O_d(a)$ in Euclidean norm for $a\le1$, by the row and column sum test. The parity bound in the equivalent norm and a Neumann series give a bounded weighted Euclidean inverse at small $a>0$. Cauchy–Schwarz with a smaller exponent gives the desired weighted absolute sum since the number of monomials through radius $r$ is polynomial in $1+r$. The operator $B$ also preserves localization by inspection. Thus $u_j,Bu_j$ are localized at any fixed step.

Moreover embedding a shorter free chain into a longer one by ignoring the extra variables gives exponentially small differences in those weighted sums, possibly reducing the weight again. For the resolvent step subtract the two defining equations. The generator discrepancy on the shorter polynomial only sees derivatives at its terminal site $N$, hence is exponentially small after decreasing the exponent, and the longer inverse satisfies the preceding bound. The same terminal estimate applies to $B$. No Wick basis needs to agree across different volumes for this comparison.

## Expanding the equilibrium averages

All fixed monomial moments are uniformly bounded for $T\ge0$. For example the position Hessian is bounded below by $k$, so the Brascamp–Lieb variance inequality under each linear tilt bounds the second derivative of a single-coordinate log moment generating function by $1/k$. Symmetry at zero tilt gives a Gaussian tail. Use Hölder for products. In particular the resolvent remainder above is bounded by a constant times $T^{h+1}$.

Integrate out momenta exactly. For positions use
$$
 \mu_T(q_i f)=\sum_l (K^{-1})_{il}
   \big[\mu_T(\partial_l f)-T\mu_T(c_l f)\big].
$$
In each monomial choose the leftmost available slot. The first term decreases degree by two, the second consumes one temperature order. Stop each branch at a constant or at the first omitted order, using the moment bounds there. This finite algorithm through order $h-j$ computes the contribution of $\mu_T(p_0u_j)$, with uniform remainder. The rows of $K^{-1}$ have uniformly exponentially decaying absolute tails by expanding about $(k+2)I$ with remainder row ratio $2/(k+2)$. Thus every polynomial operation here preserves localization. The coefficient limits are exponentially accurate as well. For rows based at $i\le N/2$ only terms with at least $N/2$ steps can detect the free cut in the geometric series. The other input rows already have exponentially small total weights. Equivalently one may use these estimates in smaller exponential weights by splitting path lengths at $N/2$.

At fixed $\eta>0$ use finite-time convergence and the unit variance bound to pass to the half-line. The coefficient limits are continuous to $\eta=0$ by uniform convergence. The uniform error survives $\eta\downarrow0$ by the cited equilibrium integral result. Fourier summability and the frequency gap yield the claim for the work.

Finally $u_0=(zGe_0)\cdot p-(KGe_0)\cdot q$, so its pairing with $p_0$ is temperature independent. In the harmonic pairing of $p_0$ with $R_0 B u_0$ only first Wick degree survives. Replace $(Dq)_i^3$ by $3V_{ii}(Dq)_i$ and use $R_0 q=(q+R_0p)/z$ componentwise. This gives the two displayed coefficients.

## Joint cold and slow driving

The argument also gives a low-frequency conclusion beyond a fixed-frequency expansion. Let the drive period depend on temperature with $\theta(T)\to\infty$ and $\theta(T)\le T^{-p}$ for any fixed finite $p>0$. Then
$$
 \lim_{T\downarrow0}\theta(T)^2 W(T)
   =2\gamma(K^{-2})_{00}\sum_{m\ne0}(2\pi m)^2|f_m|^2.                     \tag{7}
$$
In particular the free-end absorption is quadratic in frequency along every such joint limit. No claim at fixed positive temperature and arbitrarily small frequency is required.

Here is the extra uniform estimate. In harmonic finite volume on polynomials odd under **simultaneous inversion of all positions and momenta** and of fixed bounded degree $d$, the inverse of $i\omega-L_0$ is bounded uniformly in volume and all real $\omega$, including zero. This is a different parity from momentum reversal. The assertion away from zero was proved above. If it failed at zero we could take unit vectors $u$ with $\omega\to0$ and $(i\omega-L_0)u\to0$. The real part forces $\|u-\Pi u\|\to0$, where $\Pi$ keeps only the part even in each momentum separately. All operators $L_0$ on these bounded-degree spaces have a common norm bound, as follows on Wick tensors or from the row and column sums above. Thus $\|A\Pi u\|\to0$ with $A=L_0-S$.

Put $x=K^{1/2}q$ so that $x,p$ have independent standard Gaussian coordinates. Write $R(a,b)$ for the infinitesimal orthogonal rotation with matrix $ab^*-ba^*$ acting by differentiation on functions. Use $e_i$ for position axes, $h_i$ for momentum axes and $v_i=K^{1/2}e_i$ in the position subspace. Then $A=\sum_i A_i$ with $A_i=R(v_i,h_i)$. Since $A_i\Pi u$ is odd in momentum $i$ and even in the others,
$$
 \sum_i\|A_i\Pi u\|^2=\|A\Pi u\|^2\to0.                                   \tag{8}
$$

For any fixed distance $m$ and $|i-j|\le m$, the generator $R(v_j,h_i)$ is a bounded-length iterated bracket of the $A_l$ up to sign. Indeed at adjacent sites the bracket gives $R(h_i,h_j)$ up to sign since $(v_i,v_j)=-1$. Bracketing along the path gives all momentum rotations on the path, and one more bracket with $A_j$ gives the desired generator. For $i=j$ use $A_i$ itself. Each factor $A_l$ has norm at most $d\sqrt{k+4}$ on these degrees because it acts slot by slot on Wick tensors. Expanding a bracket into products and bounding all but the rightmost factor proves
$$
 \sum_i\Big\|R\Big(\sum_{|i-j|\le m} a_{ji}v_j,h_i\Big)\Pi u\Big\|^2
 \le C_{m,d}\sum_l\|A_l\Pi u\|^2
$$
for uniformly bounded coefficients (the constant may depend on their bound). Only a bounded number of paths use any given site.

Choose a polynomial $P_m$ with $\|K^{1/2}P_m(K)-I\|\le\epsilon<1/(2d)$ by uniform approximation on $[k,k+4]$. The coefficients $a_{ji}=(P_m(K))_{ji}$ are bounded and vanish outside distance $m$. Thus the estimated generators approximate the independent rotations $B_i=R(e_i,h_i)$. More explicitly, writing $D=K^{1/2}P_m(K)-I$ on the position space, the sum over $i$ of squared norms of $R(De_i,h_i)$ applied to any one-slot vector is at most $\epsilon^2$ times its squared norm: the position part uses $DD^*$ and the momentum part uses the squared column norms. On tensors of degree at most $d$ the sum is bounded by $d^2\epsilon^2$ times squared norm by the slotwise triangle inequality. But
$\sum_i\|B_i f\|^2\ge\|f\|^2$ for any polynomial of odd total parity. Indeed the independent plane rotations have integer Fourier weights and simultaneous rotation by $\pi$ acts by minus one, excluding the zero weight. This contradicts (8) since $\|\Pi u\|\to1$. The claimed harmonic bound follows.

Apply the recursion to
$Q_T(z)=\mu_T(q_0R_T q_0)$ in finite volume. The starting polynomial is odd and $B$ preserves this parity. Hence the conjugation and recursion estimates for each harmonic inverse now hold uniformly down to zero frequency. At the last remainder the anharmonic inverse still costs $\gamma^{-1}+|\omega|^{-1}$. We obtain bounded continuous coefficients $a_j$ down to zero, with exponentially convergent finite-chain approximations, and
$$
 \operatorname{Re} B_T(i\omega)/\omega^2
   =\operatorname{Re}\sum_{j=0}^h T^j a_j(i\omega)
       +O_h\big(T^{h+1}(1+|\omega|^{-1})\big),\qquad \omega\ne0.
$$
Indeed in finite volume $p_0=L_Tq_0=-L_T^*q_0$, giving $B_T(z)=z\mu_T(q_0^2)-z^2 Q_T(z)$ with the finite-chain interpretation. Pass the resulting inequality to the half-line at each nonzero frequency as above. The harmonic formula yields $\operatorname{Re}a_0(0)=2\gamma(K^{-2})_{00}$. Choosing $h+1>p$ gives a vanishing remainder uniformly in all drive modes. Dominated convergence with the weight $m^2|f_m|^2$ proves (7).

Run `python check.py` with NumPy. It independently differentiates the finite harmonic response after a bondwise stiffness perturbation and compares volumes. It does not simulate the driven law.
