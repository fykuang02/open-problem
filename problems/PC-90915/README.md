# PC-90915 · The sink exponent in the very slow Drude regime

For the [listed donor–bridge–acceptor problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090915/), put $p=2N-1$. In the thermal Gaussian continuum interpretation of the specified oscillator bath I obtain
$$
 \boxed{\quad
 \min(p,\alpha/2)\le
 \liminf L^{-1}\log \mathcal T\le\limsup L^{-1}\log \mathcal T\le p ,
 \qquad \mathcal T=\sigma_E/(\hbar k_{\rm ET}).
 \quad} \tag{1}
$$
In particular **$\Phi=2N-1$ throughout $\alpha\ge4N-2$**, independently of the allowed fixed scaled energies and spatial correlation. This agrees with the direct sink wing there. The result is partial. I do not assume that the block formula in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/7892) is exact. The other regimes, their actual boundaries and a general exclusion of flickering resonance are open here.

The [flickering-resonance paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC4104919/) and [competing transfer dynamics](https://arxiv.org/abs/1306.4717) motivate the distinctions between mechanisms. The proof instead uses a dissipative-chain inequality. Pointwise Drude field variance would be infinite. We use a time-integrated high-frequency bound and retain the bath commutator in estimating the low-frequency field.

## 1. Exact conventions and the Gaussian limit

Use $\hbar=\sigma_E=1$, hopping and drain rate $\theta=e^{-L}$, $\beta=\tilde\beta\sqrt L$, $\lambda=\beta/2$, cutoff $\gamma=\theta^\alpha$. Constants can depend on the fixed scaled data and $N$. Take the free oscillator Hamiltonian to be that equilibrated with the donor. Equivalently shift the oscillator coordinates to its minima, first with finite cutoffs. The residual site fields $F_j$ are centered differences from site 1 with spatial covariance matrix
$$
 M_{ij}=R_{ij}-R_{i1}-R_{1j}+1
$$
and the deterministic energies become $e_j=\bar E_j+2\lambda(1-R_{j1})$. In particular $F_1=0$, $e_1=0$. The no-jump equation in this interaction picture, in a thermal purification, is
$$
 i\dot\psi_j=(e_j+F_j(t)-i\theta\,1_{j=N}/2)\psi_j
                 +\theta(\psi_{j-1}+\psi_{j+1}),\qquad
 S(t)=\sum_j\|\psi_j(t)\|^2,\qquad -\dot S=\theta\|\psi_N\|^2. \tag{2}
$$
There is no return from the trap. Ghost endpoints are zero and the initial site is 1. Thus $\mathcal T=\int_0^\infty S(t)dt$.

For $u>0$ the scalar unsymmetrized covariance, multiplied by $M$ for the different sites, is
$$
 K(u)=\lambda\gamma[\cot(\beta\gamma/2)-i]e^{-\gamma u}
 +\sum_{\ell\ge1}c_\ell e^{-\nu_\ell u},\qquad
 c_\ell=\frac{4\lambda\gamma}{\beta}\frac{\nu_\ell}{\nu_\ell^2-\gamma^2},
 \quad \nu_\ell=2\pi\ell/\beta,\quad K(-u)=\overline{K(u)}.
$$
This is the [Drude Matsubara expansion](https://qutip.org/HierarchicalEOM.jl/stable/bath_boson/Boson_Drude_Lorentz/), also obtained by inserting the partial fractions of $\coth$ into the cosine transform. For large $L$, $0<c_\ell\le C\gamma\beta/\ell$. In particular $\sum c_\ell/\nu_\ell=O(\gamma\beta^2)$.

To specify all field manipulations, use the approximate identity $f_R(u)=R e^{-R|u|}/2$ and replace $K$ by $K_R=f_R*K$ on the full real line. This multiplies its spectrum by $R^2/(R^2+\omega^2)$, preserving the thermal ratio and positivity and giving finite field variance. Use the shifted energies above (the finite-cutoff shift also converges to them). All estimates below on a finite interval pass to $R\to\infty$ **before** taking the slow-bath or infinite-time limits. Coordinate translations need not converge as Fock-space unitaries in the infrared. Only the shifted thermal expectations enter.

Here are details for the contour estimates used below. At finite variance, thermal Gaussian moments of $2m$ free insertions are sums of pairings bounded by $(2m-1)!!$ times the largest variance to power $m$. On a thermal vector, the analogous norm bound for $m$ fields is the square root of this estimate. These estimates and ordered-simplex factorials allow Dyson expansion on finite intervals, also with finitely many extra insertions. One may first use a finite oscillator approximation: partition the integrable regularized spectral measure into finitely many modes respecting the thermal ratio, then pass at fixed time by dominated convergence of the series. Propagators between insertions are contractions since the only anti-Hermitian term is the drain. This argument works also with independent classical Gaussian fields added. For a finite mode approximation all covariance integrals in bounds on a time interval ending at $2T$ are first restricted to $[-2T,2T]$. Only after passing to the regularized continuum at fixed $T$ do we use full-line integrals in (4).

For two physical Gaussian covariances interpolate linearly by independent fields weighted by square roots of the interpolation coefficients. Differentiating each Wick product marks one pair. After fixing its positions, all other pairings sum back to the original forward and backward propagators with two site projectors inserted. Their joint expectation has modulus at most one by contraction. Summing both contour placements and site labels bounds the survival difference at time $t$ by
$$
 C_N t\int_{-t}^t |K^{(1)}(v)-K^{(2)}(v)|\,dv . \tag{3}
$$
There is no exponential in time in this estimate. Similarly a single extra centered field at the observation time must pair with a contour insertion. Its expectation between the two branches with a system operator of norm at most one is bounded by $C_N$ times the full-line $L^1$ norm of its cross covariance with the driving field. In both arguments fixing marked times amounts to splitting the ordered simplexes at those times, with exactly one copy of each ordering. Since $K\in L^1$ at each fixed parameter, (3) gives a unique finite-time survival limit, locally uniform, independent of the regularization within this convergence class. The limit is decreasing in $[0,1]$.

## 2. A uniform integrated escape estimate

Let $T\ge1$ and $\Lambda=(e+T)^4\theta^{-4}$. Split the regularized Gaussian bath into independent parts with covariances $K_< = f_\Lambda*K_R$ and $K_>=K_R-K_<$, both physical by the spectral multipliers. Uniformly in $R$,
$$
 \|K_>\|_1\le C(1+\beta)^3(1+\log\Lambda)/\Lambda,\quad
 K_<(0)\le C(1+\beta)^3(1+\log\Lambda),\quad
 \|\Im K_<\|_1\le 2\lambda . \tag{4}
$$
Indeed the real exponential $e^{-\nu|u|}$ and its odd version have translation difference in $L^1$ at most $4\min(|h|,1/\nu)$ for shift $h$ by bounded variation and the triangle inequality. Average over $f_\Lambda$ and sum $c_\ell\min(1/\Lambda,1/\nu_\ell)$ by splitting at $\nu_\ell=\Lambda$. For the variance sum use $\min(1,\Lambda/\nu_\ell)$ instead. Convolution by $f_R$ does not enlarge these estimates. The last bound uses the exact imaginary part.

We need a bound on site cross terms that retains **both** populations. Let $B$ be a low field difference at the observation time $s$ and let $\Psi(s)$ be the whole no-jump vector. With $U$ the evolution up to $s$, every $a$-fold nested commutator with this fixed $B$ satisfies
$$
 \|\operatorname{ad}_B^a U\|\le (C_N\lambda)^a,\qquad a\ge1 .
$$
Indeed $[B,F_j(u)]$ is a scalar controlled by the imaginary covariance in (4). Conjugating the evolution by $e^{ixB}$ adds a bounded real time-dependent diagonal potential linear in $x$. Its $a$-th derivative is bounded by the $a$-th power of the integrated norm by Duhamel expansion, since the factorial cancels the simplex. The binomial commutator identity and initial Gaussian moments now give
$$
 \|B^m\Psi(s)\|\le(C_N\lambda+\sqrt{2m\,\langle B^2\rangle_0})^m .
$$
Equivalently this calculation can be done with finitely many oscillators and then passed through the inserted-field series. Choose $m=\lceil10\log\Lambda\rceil$ and $D$ twice the bracket above, increased to dominate one and the deterministic energy differences, using the maximum over adjacent field differences. Spectral truncation at $D$ gives
$$
 \|B\psi_j(s)\|\le D\|\psi_j(s)\|+D\,2^{-m}.
$$
Indeed $(1_{|B|>D}B)^2\le D^{2-2m}B^{2m}$ and site projections commute with $B$. Here $D$ is bounded by a fixed polynomial in $1+L+\log(e+T)$. The high-field contribution to any adjacent cross term is bounded instead by the single marked insertion estimate and (4). In particular, over an interval of length $T$ the integrated additive errors are at most $C(1+T)^{-2}$ for large $L$, since $T\Lambda^{-1}$ absorbs the displayed polynomial in the first bound of (4) and the low-field tail is smaller.

Write $I_j=\int_T^{2T}\|\psi_j(s)\|^2 ds$, $S=S(T)$. Integrate the derivative of $\langle\psi_{j+1},\psi_j\rangle$ in (2), isolate the coupling to $\psi_j$ in the first slot, and bound the remaining terms by Cauchy–Schwarz. For $1\le j<N$,
$$
 \theta I_j\le 2S+C(1+T)^{-2}
 +3D\sqrt{I_jI_{j+1}}
 +\theta\big(I_{j+1}+\sqrt{I_{j+1}I_{j-1}}+\sqrt{I_j I_{j+2}}\big).
 \tag{5}
$$
Also $\theta I_N\le S$. To see why the term involving $j-1$ does not lose powers of the hopping, use
$$
 w_j=(64D/\theta)^{j-1} 8^{j^2-1},\qquad
 Z=\max_j w_j\sqrt{I_j}.
$$
At an interior maximizer multiply (5) by $w_j^2/\theta$. The last four terms have total coefficient of $Z^2$ less than $1/2$, using $w_j^2/(w_{j-1}w_{j+1})=1/64$ and $w_j/w_{j+1}\le\theta/(64D)$. The same holds at 1 with the ghost term zero. At $N$ use the drain inequality. Since $T S(2T)\le\sum I_j\le NZ^2$, this gives for a fixed exponent $b$
$$
 S(2T)\le C\theta^{-p}\frac{(1+L+\log(e+T))^b}{T}
                 [S(T)+(1+T)^{-2}] . \tag{6}
$$
It holds also for the limiting bath, by the uniform estimates. Apply (6) twice, at $T$ and $T/2$, to get for $T\ge2$ a bound $C\theta^{-2p}(1+L+\log(e+T))^{2b}/T^2$. Integrating this above $2\theta^{-p}$ in survival time and using one below gives $\mathcal T\le C'\theta^{-p}(1+L)^{2b}$. A single finite-time comparison would not justify this tail conclusion.

## 3. Survival on the slow side

Compare (2) with real stationary Ornstein–Uhlenbeck site differences of covariance $M e^{-\gamma |u|}$. Using (3), $\lambda\gamma\cot(\beta\gamma/2)=1+O(\beta^2\gamma^2)$, and the Matsubara sum bound, the difference at $t$ is at most
$$
 C[(\lambda\gamma+\beta^2\gamma^2)t^2+\gamma\beta^2 t] . \tag{7}
$$
Take $t=\theta^{-s}$ with $0<s<\min(p,\alpha/2)$. This error tends to zero. It remains to show a fixed positive survival probability for the classical comparison.

Choose an initial field event of probability bounded below, on which all non-donor random coordinates are bounded and all energies relative to the donor have absolute value at least two. This is possible for large $L$: each deterministic difference either grows like a nonzero multiple of $\sqrt L$ or is zero, and the difference covariance on the remaining coordinates is nonsingular. Stop at a change of any field by $1/2$. The conditional stopping probability up to $t$ tends to zero by the OU equation, bounded initial data and $\gamma t=o(1)$ (apply the martingale maximal inequality to the exponentially rescaled process).

In this stopped region the instantaneous matrix $H$ in (2) has a simple eigenvalue $\zeta$ near zero with rank-one spectral projector $\Pi$. Indeed the radius-$1/2$ resolvent contour gives $\|\Pi-|1\rangle\langle1|\|=O(\theta)$ and bounded derivatives through order two in the diagonal fields, uniformly by a Neumann series. Solving the complementary tridiagonal equation by the same series, the last component of a normalized right eigenvector is $O(\theta^{N-1})$ since each hop advances by at most one. Taking its expectation of the anti-Hermitian part gives $0\ge\Im\zeta\ge-C\theta^p$.

Apply Itô's formula up to stopping to $\|\Pi\psi\|^2$, with $\psi$ now the classical chain vector. The evolution contribution is $2\Im\zeta\,\|\Pi\psi\|^2$ since the spectral projector commutes with $H$. The other drift has magnitude $O(\gamma)$ by bounded field coordinates, derivatives and contractivity. There is no quadratic variation of $\psi$ itself. The stopped stochastic integral has mean zero. Hence the stopped expectation conditional on the initial event is at least $1-O(\theta)-C t(\theta^p+\gamma)$. Removing stopped paths costs $o(1)$ by boundedness of $\Pi$. This proves the desired positive lower bound, and (7) transfers it to the quantum survival. Monotonicity gives $\mathcal T\ge t S(t)$, proving (1).

## 4. Conditional simplification of the proposed crossover calculation

There is also an exact reduction of the *candidate*, without asserting kinetic closure. Let $n=N-1$, $d$ be the minimum of the three direct costs, $A_i$ the minimum entrance cost from donor to a bridge $i$ steps away, $B_j$ the minimum exit cost to the acceptor over $j$ steps, all including the stated Boltzmann terms. Write $C$ for a nearest-neighbour internal bridge cost. The costs here are exactly the three displayed block formulas of the question, omitting disallowed mechanisms. Then
$$
 \Phi_{\rm cand}=\min\left\{d,\
  \min_{1\le i<n}\max(A_i,B_{n-i}),\
  \max\left(C,B_1,\min_{1\le i\le n-2}A_i\right)\right\}.
$$
One intermediate bridge gives the middle term. With two or more, every interior jump costs at least $C$ by monotonicity of $1-\rho^m$ and of $\max(2m,\alpha)$. Furthermore $B_1\le\tilde\beta\tilde\delta+3$ by the sink whereas $B_j\ge\tilde\beta\tilde\delta+4$ for $j\ge2$. Use unit steps after entry to attain the last term. This also precludes improvement by adding backward internal bridge links with the same detailed-balance saddle costs. It reduces the candidate to linearly many comparisons. For $\alpha\ge 2p$ every path except direct sink transfer must use an entrance or direct nonsink block of cost at least $\alpha$, so the candidate equals $p$ as claimed.

Run `python -B -I -X utf8 check.py` for separate checks of the estimates and the candidate reduction. See [output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
