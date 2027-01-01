# Reducing smooth three-body Landau-level kernels to fixed pair kernels and a Hölder obstruction

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for the [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090865/) [PC-90865, #7210](https://github.com/OpenRSI-Foundation/physics-commons/issues/7210).

## Result

Use Milestone 2 with $k=3$ and assume the stated Hermiticity and particle-hole symmetry of the **total** Hamiltonian. Assume additionally that the cubic kernel on the plane of zero total momentum is $C^2$, with all derivatives through order two bounded by $C\exp(-c\sum |q_i|^2)$ for some $c>0$. Then there is a single real, radial, continuous Gaussian-bounded pair kernel giving a Milestone 2 Hamiltonian differing by $o(1)$ in operator norm on the half-filled spaces. Conditions (G) and (S) transfer in both directions with the same low-band dimension. The original pair kernel only needs the regularity in the problem.

For each $0<\alpha<1$ there is also a fixed compactly supported Hölder-$\alpha$ cubic kernel for which the natural integral replacement below has **unbounded** error along a subsequence, even after arbitrary scalar shifts. This concerns this approximation, without ruling out other reductions.

[#8026](https://github.com/OpenRSI-Foundation/physics-commons/issues/8026) ([proof](https://github.com/DavetheSlayer/physics-commons-solutions/tree/08e0dc01a0f277a87eadb4e2bd7a5aeac20553b4/pc-90865)) gives the finite-size identity and explicitly leaves the fixed-kernel replacement open in revised Theorem 4. [#13051](https://github.com/OpenRSI-Foundation/physics-commons/issues/13051) ([proof](https://github.com/yuema137/physics-commons-tasks/tree/3866434f7b3099bf7d02dd6046389f59afa40912/results/pc-090865-ordering-momenta)) excludes drifting nonzero ordering momenta under (G) for admissible pair interactions. I use a shifted version of its packet estimate. The [trial-wavefunction literature](https://arxiv.org/abs/2008.01087) concerns evidence for a gap. This argument does not establish a gap. A Gaussian-bounded Milestone 2 pair kernel need not factor as the particular Gaussian times a polynomially bounded function required in the main Task.

## 1. Exact contraction and its continuum candidate

Set $h=2\pi/L$, $h^2=2\pi/N$, $B(q)=\rho(q)\rho(-q)$ and $s(q,p)=\sin((q_1p_2-q_2p_1)/2)$ for two vectors. Write $w$ for the cubic kernel. For an ordered triple $(a,b,c)$ of sum zero the Weyl matrices from the question multiply with phase $\exp(i a\times b/2)$, hence $[\rho(a),\rho(b)]=2i s(a,b)\rho(a+b)$ by the canonical anticommutation relations. Reversing a triple product and subtracting gives

$$
\rho(a)\rho(b)\rho(c)-\rho(c)\rho(b)\rho(a)
=2i s(a,b)[B(a)-B(b)+B(c)] .
$$

Indeed expand the difference with three adjacent commutators. The cyclic cross products agree. Average the total Hamiltonian with $\Theta H^\dagger\Theta^{-1}$, which leaves the coefficients unchanged, fixes every quadratic product and replaces each cubic word by half this difference in the average. Finally take the Hermitian part. In the normalization $L^{-2}\sum K(q)B(q)$ add to the real original quadratic coefficient the following kernel

$$
\begin{aligned}
F(q,p)&=s(q,p)\operatorname{Re}\left(i\big[w(q,p,r)-w(r,q,p)+w(p,r,q)\big]\right),\quad r=-q-p,\\
K_N(q)&=L^{-2}\sum_{p\in h\mathbb Z^2}F(q,p),\\
K(q)&=(2\pi)^{-2}\int_{\mathbb R^2} F(q,p)\,d^2p .
\end{aligned}
$$

Here $K_N$ is exact, $K$ is the proposed replacement. The three terms put $q$ at each successive slot with the other momenta following cyclically. If $p$ or $r$ has both indices divisible by $N$, the sine vanishes, justifying the unrestricted sum. The outer sum still excludes the central modes. Simultaneous rotation invariance and Gaussian domination give radiality, continuity and Gaussian decay of $K$. The pair operator is automatically Hermitian and particle-hole symmetric.

## 2. Two derivatives suffice

For some $a>0$,

$$
\sup_{q\in h\mathbb Z^2} e^{a|q|^2}|K_N(q)-K(q)|=o(h^2).
$$

To see this, multiply $F$ by the displayed weight, choosing $a$ small so its first two $p$ derivatives and itself still have joint Gaussian decay. Integrate the Taylor expansion in each centered square of side $h$ about its grid point. The linear and mixed terms vanish and the quadratic correction is $h^4\Delta_p/24$ applied to the weighted function there. The integrated remainders sum to $o(h^2)$ uniformly in $q$. Indeed on compact sets the Hessian is uniformly continuous, and off large compact sets the sum divided by $h^2$ is dominated by a Gaussian tail in $p$ or an exponentially small bound in $q$ after summing the Gaussian in $p$. By the same compactness and tail argument $h^2$ times the sum of Laplacians tends uniformly to their integral, zero by decay. This cancellation is important at exactly two derivatives.

Here is the operator estimate for **any** $a>0$ and unit vector $\psi$,

$$
\sum_{q\in h\mathbb Z^2} e^{-a|q|^2}\|\rho(q)\psi\|^2\le C_a N^2. \tag{1}
$$

For completeness, let $W(q)$ be the one-body Weyl matrices. The packet identity of #13051 reads

$$
N^{-1}\sum_q e^{-|q|^2/4} e^{iq\cdot x} W(q)=|v_x\rangle\langle v_x|,\quad
v_x(j)=(2/N)^{1/4}\sum_{\ell\equiv j\pmod N}
 e^{-(h\ell+x_1)^2/2}e^{ih\ell x_2}.
$$

It follows by Poisson summation in the first index in each matrix entry and completion of the square. The norms are uniformly bounded by summing one Gaussian over lifts spaced by $L$, and the other over all integers spaced by $h$, using Cauchy–Schwarz in each residue class. **Shift only the Gaussian** on the left to $e^{-|q-q_0|^2/4}$ with $q_0$ any grid point. The Weyl law gives a phase times $W(q_0)$ times the original packet matrix at a translated $x$. This is still rank one of bounded norm. Its second quantization as a one-body sum is one creation times one annihilation operator, also of bounded norm. Parseval in $x$ applied to its action on $\psi$ proves (1) with a shifted Gaussian of exponent $1/2$. Cover the plane by unit squares and take $q_0$ nearest each center. The shifted weight is bounded below throughout that square and the desired weight is bounded above there by summable Gaussian majorants, proving (1).

Since $B(q)$ is positive and equals $\rho(q)^\dagger\rho(q)$, the many-body error is bounded by $L^{-2}o(h^2)C_aN^2=o(1)$. If either sequence has (G), the eigenvalue min-max principle transfers its low-band width with at most twice the error and keeps a fixed positive gap to the rest. The low projections differ by $o(1)$ in norm, for example by integrating the resolvent identity around a circle of radius $\Delta/2$ centered at the first ground energy. Each fixed local density product has bounded norm uniformly by the packet identity integrated against the fixed test functions with measure $d^2x/(2\pi)$ and subtraction of the bounded central terms. The suprema of the absolute quadratic forms in (S) therefore differ by $o(1)$ by projecting and renormalizing each unit vector into the other band.

## 3. Why bare continuity needs different reasoning

Let $I=[1,2]$ and use the real Banach space of symmetric $C^{0,\alpha}$ functions $f$ on $\mathbb R^3$ supported on $I^3$ with the usual supremum plus Hölder norm. Set

$$
 w(a,b,c)=-i s(a,b) f(|a|^2,|b|^2,|c|^2)
$$

on the zero-sum plane. This extends by the same formula, is invariant under proper rotations, and has compact support. Momentum inversion leaves $w$ unchanged, conjugation changes its sign, and reversing the triple on the plane changes its sign. Thus the pure cubic sum is Hermitian and particle-hole invariant. Here $F(q,p)=s(q,p)^2 f(|q|^2,|p|^2,|q+p|^2)$.

Take the expectation difference between the Slater vectors occupying the even orbitals and a contiguous half of the orbitals, in that order. Applied to the many-body replacement error this gives a sequence of bounded real linear functionals $\ell_N$ of $f$. At a momentum $q=h(m,n)$ with $|q|^2\in I$, write $D(q)$ for this difference on $B(q)$. For large $N$, $0<|n|\le C\sqrt N$ gives

$$
D(q)=(N/2)\mathbf1_{n\ {\rm odd}}-|n|.
$$

Indeed the squared norm counts occupied sites shifted into vacancies, since the changed occupations are orthogonal. For $n=0$ the even sum vanishes and the contiguous sum has modulus at most $1/|\sin(\pi m/N)|\le C\sqrt N$, since $|m|\asymp\sqrt N$. Thus $|D|\le CN$ everywhere on the annulus.

Choose a smooth nonnegative symmetric cutoff $\chi$ bounded by one, supported inside $I^3$ and equal to one near $(3/2,3/2,3/2)$. Fix $0<\varepsilon<1/4$ and set

$$
 f_N(u)=N^{-\alpha}\chi(u)\prod_{j=1}^3
 (1-\operatorname{dist}(u_j/h^2,\mathbb Z)/\varepsilon)_+ .
$$

These have bounded Hölder norm for fixed $\varepsilon$ by interpolating the sup bound and the $O_\varepsilon(N^{1-\alpha})$ Lipschitz bound. In the double lattice sum all tent factors equal one. Its contribution to $\ell_N$ is at least $cN^{1-\alpha}-O(N^{1/2-\alpha})$, with $c$ independent of $\varepsilon$. To check the positive term, use a small open product box of $(q,p)$ around two vectors of squared length $3/2$ at angle $120^\circ$. The cutoff is one and the sine squared bounded below. There are at least $c' N^2$ such grid pairs with $n$ odd by elementary interval counting, each contributing order $N$ before the factor $N^{-\alpha}L^{-4}$. The negative part costs $O(\sqrt N)$ per pair off $n=0$, and $O(N)$ on only $O(N^{3/2})$ pairs with $n=0$.

For the integral replacement, the allowed $|p|^2\in I$ occupy intervals of total length $O(\varepsilon)$ by the second tent. Polar integration gives $\sup |K(q)|\le C\varepsilon N^{-\alpha}$. The outer sum contains $O(N)$ terms, so its contribution has absolute value at most $C'\varepsilon N^{1-\alpha}$. Fixing sufficiently small $\varepsilon$ proves $\sup_N\|\ell_N\|=\infty$. By the uniform boundedness principle there exists a **single fixed** $f$ with $\sup_N|\ell_N(f)|=\infty$. A scalar shift cancels in the two expectations, proving the asserted obstruction. No spectral conclusion is drawn from this last example.

## Reproduction

Run `python -I -B check.py` with Python 3.10 or newer. The check enumerates the two Slater probes on finite grids and compares the contracted Gaussian lattice sum to a closed Gaussian integral. These are numerical checks of identities, independent of the limiting argument. The output in [check_output.txt](check_output.txt) is a local check. This problem uses expert review.
