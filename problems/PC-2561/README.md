# PC-2561 · Positive diffusive-scale boundary work in equilibrium linear response

**Partial result.** Consider the actual unpinned quartic chain in the question at zero static tension, started at thermal equilibrium. Insert an amplitude parameter $\varepsilon$ in the oscillatory force, so it is $\varepsilon n^{-1/2} f(s)$, with $f(s)=\widetilde F(s/\theta)$ smooth, real, periodic and mean zero. Let $T=T_\ell>0$, flip rate $\gamma>0$, and left friction $\lambda>0$ with Langevin noise amplitude $\sqrt{2\lambda T}$. Write $p=p_n$ for the right end momentum and define the expected work per $n$ up to time $n^2t$ by

$$
 \mathcal W_n(t,\varepsilon)
 =\frac{\varepsilon}{n^{3/2}}\int_0^{n^2t} f(s)\,E_\varepsilon[p(s)]\,ds .
$$

For $\omega_k=2\pi k/\theta$, write $f(s)=\sum_{k\ne0} f_k e^{i\omega_k s}$. There exists a response $\chi_\infty(i\omega)$ independent of the thermostat friction, for every $\omega\ne0$. For $t\ge0$,

$$
 \lim_{\varepsilon\to0}\frac{\mathcal W_n(t,\varepsilon)}{\varepsilon^2}
 =t\sum_{k\ne0}|f_k|^2\operatorname{Re}\chi_\infty(i\omega_k)
 +O_f(n^{-2}+t n^{-3}).
 \tag{1}
$$

The leading work rate is strictly positive for every nonzero drive. There is no mechanical term here since $\bar F=0$. The order of limits matters. Equation (1) concerns the quadratic coefficient at each finite $n$. No uniform remainder in $\varepsilon$ is assumed or proved. The nonlinear work at fixed amplitude, local equilibrium with changing temperature, nonzero tension and the coupled hydrodynamic PDEs remain open in this answer.

## 1. Equilibrium dynamics and parity

Use stretches $r_j=q_j-q_{j-1}$, $1\le j\le n$, and $p_0,\ldots,p_n$. Let $V(r)=r^2/2+r^4/4$ and $H=\sum p_j^2/2+\sum V(r_j)$. With no forcing, use the backward semigroup $P_s$ and generator $L=A+S$,

$$
 A=\sum_{j=1}^n [(p_j-p_{j-1})\partial_{r_j}
 +V'(r_j)(\partial_{p_{j-1}}-\partial_{p_j})],\qquad
 S=\lambda(T\partial_{p_0}^2-p_0\partial_{p_0})
 +\gamma\sum_{j=1}^n(\mathcal F_j-I),
$$

where $\mathcal F_j$ reverses $p_j$. Use the product Gibbs probability $\mu\propto e^{-H/T}dr\,dp$ and complex $L^2(\mu)$, conjugate-linear in the first slot. Write $J$ for reversal of **all** momenta. Then $P_s$ is a strongly continuous contraction and $P_s^*=JP_sJ$.

Here are details ensuring the adjoint statement applies to the full generator domain. The Hamiltonian flow preserves volume and $H$ and is reversed by $J$. The exact noise step is self-adjoint, preserves $\mu$ and commutes with $J$. The symmetric splitting with Hamiltonian half-steps on each side of a noise step has these invariant and reversed-adjoint identities at each mesh, also for its powers. At fixed $n$ these approximations converge at fixed time. Indeed the unforced chain is nonexplosive by stopping $H$ and using $LH=\lambda(T-p_0^2)$. Truncate the Hamiltonian vector field smoothly outside a ball. With the same Brownian motion and flip clocks, the one-step mean absolute discrepancy from exact evolution over time $h$ is $O((1+|X|)h^{3/2})$ from starting state $X$. To see this, express the drift contribution by the linear noise propagator (OU damping and flip signs), whose norm is at most one. Replacing the truncated drift by its initial value costs this order by the Lipschitz bound and mean displacement $O((1+|X|)\sqrt h)$. Replacing its propagator by identity costs $O(h^2)$ since a jump has probability $O(h)$. The same estimates apply to the two drift half-steps. The coupled step is Lipschitz with factor $e^{Ch}$. Summing local errors therefore controls the maximum mesh discrepancy in mean by $O(\sqrt h)$ on any fixed interval. Remove the cutoff by localization, since the exact path stays in a compact set with arbitrarily high probability and the intermediate Hamiltonian steps from a compact set move by $O(h)$. Passing the splitting identities first on bounded continuous functions and then by density gives invariance and the adjoint identity. Strong continuity follows from stochastic continuity and density.

Polynomials are in the generator domain with the displayed action by Itô's formula, stationarity, finite moments and strong continuity. Put $\kappa=\min(\lambda,2\gamma)$ and $u_-=(u-Ju)/2$. For every $u\in D(L)$,

$$
 -\operatorname{Re}\langle u,Lu\rangle\ge\kappa\|u_-\|^2 .
 \tag{2}
$$

Indeed for polynomial $v$, dissipativity on $u-v$ yields a lower bound $2\operatorname{Re}\langle u,-Sv\rangle-\langle v,-Sv\rangle$ for the left side. In the product basis of Hermites in momenta and orthogonal polynomials in stretches, $-S$ has eigenvalues $\lambda a_0+2\gamma\#\{j\ge1:a_j\ \text{odd}\}$ for momentum degrees $a_j$. This basis is complete by the exponential moments of the product law (an orthogonal function has identically zero Fourier transform after weighting by $\mu$). Project $u_-$ onto increasing finite subsets of the odd basis and take these as $v$ to get (2).

## 2. A size-independent resolvent bound on the imaginary axis

For $z=b+i\omega$ with $b>0$ let $R_z=(z-L)^{-1}$ and $u=R_z g$. The real part of the resolvent equation gives $\kappa\|u_-\|^2\le\|g\|\|u\|$. Also $\langle Ju,Lu\rangle$ is real by $L^*=JLJ$. Taking the imaginary part against $Ju$ gives

$$
 |\omega|\,\big|\|u\|^2-2\|u_-\|^2\big|\le\|g\|\|u\|.
$$

Consequently for **arbitrary** sources

$$
 \|R_z\|\le B_\omega=2/\kappa+1/|\omega|,\qquad\omega\ne0 .
 \tag{3}
$$

The resolvent identity gives a norm limit as $b\downarrow0$ and the same bound at $z=i\omega$. Closedness gives the right inverse there and the preceding inequality gives injectivity.

Define $\chi_n(z)=\langle p,R_z p\rangle/T$. At $z=i\omega$ the oddness of $p$ and (2) give

$$
 \kappa\|u_-\|^2\le T\operatorname{Re}\chi_n(i\omega)
 \le\sqrt T\|u_-\|,\qquad u=R_{i\omega}p .
$$

For a lower bound take the polynomial $v=p-Ap/\bar z$. Since $Ap=-V'(r_n)$ is even and $SAp=0$,

$$
 (\bar z-L^*)v=(\bar z+2\gamma)p-A^2p/\bar z,\qquad
 A^2p=-V''(r_n)(p_n-p_{n-1}).
$$

This test source is odd and $\langle v,p\rangle=T$. Pairing it with $u_-$, using the product law and writing $m_2=E_\mu[V''(r_n)^2]$, gives

$$
 \frac{\kappa}{(|\omega|+2\gamma+\sqrt{2m_2}/|\omega|)^2}
 \le\operatorname{Re}\chi_n(i\omega)\le\frac1\kappa .
 \tag{4}
$$

Moreover $\operatorname{Re}\chi_n(i\omega)=2\gamma/\omega^2+O(|\omega|^{-4})$ uniformly in $n$ as $|\omega|\to\infty$. Expand $R_z p$ through $L^3p/z^4$ with remainder $R_z L^4p/z^4$. The coefficients paired with $p$ are real, $\langle p,Lp\rangle=-2\gamma T$, and the fixed-degree local polynomials $L^j p$ for $j\le4$ have uniformly bounded norms by the product law and finite interaction range. Apply (3).

## 3. Comparing lengths and removing a time cutoff

Let $C_n(s)=E_\mu[p(0)p(s)]/T$. Couple chains of lengths $n+1$ and $m+1$, $m\ge n$, aligning their right ends. Match the initial $n$ stretches and $n$ momenta nearest the right end, and use identical flips there. The leftmost momentum in the shorter chain is left unrestricted. This also works for different fixed left frictions.

Index the matched variables by their distance $j=0,\dots,n-1$ from the right, using $r_{n-j}$ and $p_{n-j}$ in the shorter chain. Let $D_j$ be the sum of absolute differences in that pair of variables. A simultaneous flip preserves the absolute momentum difference. The equations and $|V'(x)-V'(y)|\le C(1+x^2+y^2)|x-y|$ imply, for matched indices,

$$
 D_j(s)\le\int_0^s K_j(v)\sum_{\ell=j-1}^{j+1}D_\ell(v)\,dv .
$$

Here $D_{-1}=0$, $D_n$ is the absolute discrepancy of the first unmatched momentum, and $K_j$ can be taken as a constant times one plus the squares of all incident stretches in both chains. By stationarity and quartic tails, $\|K_j(v)\|_a\le C\sqrt a$ and $\|D_j(v)\|_a\le C\sqrt a$ for all $a\ge2$, including the discrepancy bound at $j=n$. Iterate exactly $n$ times at $j=0$. No path can reach the unmatched boundary earlier. There are at most $3^n$ terms with ordered integration volume $s^n/n!$. Hölder with $n+1$ equal exponents for an $L^2$ estimate gives

$$
 |C_n(s)-C_m(s)|\le C\sqrt{n+1}\,
 \frac{(Cs\sqrt{n+1})^n}{n!}.
 \tag{5}
$$

Thus on $0\le s\le U=c\sqrt n$ the discrepancy is exponentially small in $n$ for $c>0$ sufficiently small.

Choose a smooth $\psi$ equal to one near zero and zero on $[1,\infty)$. For fixed $\omega_* >0$, any positive integer $a$, and $|\omega|\ge\omega_*$,

$$
 \left|\chi_n(i\omega)-\int_0^U
  \psi(s/U)e^{-i\omega s} C_n(s)\,ds\right|
 \le B_{\omega_*}^{a+1} U^{-a}
 \int_0^1|\psi^{(a+1)}(v)|\,dv .
 \tag{6}
$$

Indeed $\frac{d}{ds}(e^{-i\omega s}P_sR_{i\omega}g)=-e^{-i\omega s}P_sg$. Integrate by parts $a+1$ times. Only the initial boundary term survives, all derivatives of the cutoff vanishing at zero. Use contraction and (3) for the remainder. Combining (5) and (6) proves uniform convergence to $\chi_\infty(i\omega)$ away from zero with error $O_{\omega_*,a}(n^{-a/2})$. Comparison with different fixed frictions gives the same limit. In particular (4) passes to the limit.

## 4. Response of the actual finite-time work

At fixed $n$ on every finite time interval the derivative at $\varepsilon=0$ satisfies

$$
 \partial_\varepsilon E_\varepsilon[p(s)]\big|_0
 =n^{-1/2}\int_0^s f(s-v)\,C_n(v)\,dv .
 \tag{7}
$$

For justification, use the same noise in the forced and unforced equations. Between jumps the additive-noise integral equation has a differentiable flow in the initial state and forcing parameter. Jumps are linear isometries. On a fixed horizon $M$ the derivatives are bounded by $C_M\exp(C_M\sqrt{\sup_{s\le M}H_s})$, by the variational equation and $V''(r)=1+3r^2$. Constants here may depend on $n$. The derivatives are uniformly integrable for $|\varepsilon|\le1$. Indeed the energy drift is $\lambda(T-p_0^2)+\varepsilon n^{-1/2} f(s)p_n$ with martingale coefficient $\sqrt{2\lambda T}\,p_0$. For $0<b_0<1/T$ and $b(s)=b_0e^{-s}$, Itô's formula gives a nonnegative local supermartingale $e^{b(s)H_s-Cs}$ for large enough $C$. The term $-b(s)H_s$ absorbs the forcing by Young's inequality. Stopping yields an exponential tail for $\sup H$ on $[0,M]$. This proves the needed derivative bound in expectation and justifies differentiation by integrating the pathwise derivative over the parameter. Variation of constants inserts a unit momentum derivative at each earlier time. At zero drive the state there is Gibbs and future increments are independent. Gaussian integration by parts in its last momentum gives exactly $C_n(v)$, proving (7).

For the pathwise parameter differentiation, nonexplosion can be imposed on a single probability-one event for **all** bounded amplitudes. Fix a continuous Brownian path and finitely many flips on $[0,M]$. Put $b_s=\sqrt{2\lambda T}\,B_s$ for this additive Brownian term, replace $p_0$ by $\widehat p_0=p_0-b_s$ in the energy, and call the result $\widehat H$. The shifted equations are ordinary differential equations between flips. There

$$
 \frac{d}{ds}\widehat H
 =-b_s V'(r_1)-\lambda\widehat p_0(\widehat p_0+b_s)
 +\varepsilon n^{-1/2} f(s)p_n .
$$

This is bounded above by $C(1+\widehat H)$ since $|V'|\le C_0(1+V)$, with a path-dependent constant uniform on each bounded amplitude interval. Flips leave $\widehat H$ unchanged. Gronwall therefore bounds the entire family on the fixed horizon, justifying the simultaneous pathwise flow used above.

Set $M=n^2t$, $\omega_*=2\pi/\theta$, $B=B_{\omega_*}$, and $u_k=R_{i\omega_k}p$. By (7) the coefficient in (1) is

$$
 \frac1{n^2 T}\int_0^M f(s)
 \sum_{k\ne0}f_k\left\langle p,e^{i\omega_k s}u_k-P_s u_k\right\rangle ds .
$$

Here the resolvent identity under (6) evaluates the inner time integral exactly. The terms with Fourier indices summing to zero in the first part yield $t\sum_k |f_k|^2\operatorname{Re}\chi_n(i\omega_k)$. Every other first-part oscillatory integral has modulus at most $2/\omega_*$. For the transient,

$$
 \int_0^M e^{i\omega_l s} P_s u_k\,ds
 =(I-e^{i\omega_l M}P_M)R_{-i\omega_l}u_k .
$$

Together these errors are bounded by $n^{-2}(2B/\omega_*+2B^2)(\sum_k|f_k|)^2$, finite by smoothness. Taking $a=6$ in Section 3 proves (1).

## Checks and source context

Run `python -I -B check.py` in this directory with NumPy and SciPy. See [recorded output](check_output.txt). The check builds independent polynomial Galerkin matrices by Gibbs quadrature for the quartic generator at $T=1$, verifies parity adjointness, the odd-sector gap and the frequency bounds at $0.2,1.1,4,80$. These small projections are consistency tests. The bounds for the full generator were proved analytically. In the harmonic case linear observables close exactly. Direct integration of the physical mean equations with a two-harmonic force over a noninteger number of periods gives work $16.13903542$, matching the two-resolvent calculation including its transient.

[PC-2561](https://openrsi.foundation/openrsi-physics/commons/p/PC-002561/) extends the discussion of [the periodically forced FPUT chain](https://arxiv.org/pdf/2507.11319) to unpinned anharmonic dynamics. [Komorowski, Olla and Simon](https://arxiv.org/pdf/2406.11408) treat the unpinned **harmonic** hydrodynamic problem and separate thermal work in Proposition 5.2. [Bernardin and Olla](https://arxiv.org/pdf/1105.0493) develop momentum-parity methods for velocity flips. The finite-time locality comparison also relates to the [earlier pinned, zero-flip PC-2560 calculation](../PC-2560/README.md). The new target here is a length-uniform, nonzero-frequency resolvent estimate with positive flip rate and its consequence for diffusive-scale equilibrium work.
