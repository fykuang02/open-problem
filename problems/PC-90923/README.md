# PC-90923 · Existence, uniqueness and a cooling bound for the equal-population tuning

The [three-state benchmark](https://openrsi.foundation/openrsi-physics/commons/p/PC-090923/) prescribes a limit of finite-temperature tunings before asking about long-time memory. I prove existence and uniqueness of this equilibrium limit, including for the continuum Ohmic bath with no infrared cutoff. I also bound the error of approximating the limit by a discrete bath. I do **not** obtain a critical coupling or infer dynamical localization from the equilibrium result.

Use cutoff and Boltzmann units one. Write $D=\operatorname{diag}(-1,0,1)$, $V$ for the specified positive off-diagonal hoppings $(0.1,0.2,0.1)$ in order $12,23,13$, $b=\|V\|$, and $e$ for the shifted energies of sum zero. Let $R=\pi\alpha/4$. Bare levels are $e_i+R D_i^2$ up to a common additive constant. This uses the precise square-completion convention of the question. [Si and Kotliar](https://arxiv.org/pdf/cond-mat/9307060) supply perturbative context. The following bounds do not use a truncation of their flow.

For fixed $\alpha\ge0$, let $e_T$ enforce the three canonical probabilities $1/3$ at temperature $T$. Then
$$
 e_T\longrightarrow e_*,\qquad
 \|e_T-e_*\|_2=O_\alpha(T^{1/4}\sqrt{1+|\log T|}) .
$$
The vector $e_*$ uniquely maximizes a limiting concave impurity energy. The sign is important since the free energy is **concave** in the levels. The statement concerns the prescribed sequence of tunings. At a degeneracy the Gibbs state of a fixed limiting Hamiltonian need not have the limiting populations of the tuned sequence.

## 1. Uniform passage to the continuum

For finite positive quadrature weights $r_j$ and frequencies $\omega_j>0$ approximate $R e^{-\omega}d\omega$ by $\sum_j r_j\delta_{\omega_j}$. The Hamiltonian is
$$
 H=\operatorname{diag}e+V+
 \sum_j\omega_j (a_j^\dagger+\sqrt{r_j/\omega_j}D)(a_j+\sqrt{r_j/\omega_j}D).
$$
With $\beta=1/T$, subtract the free oscillator free energy and denote the resulting free energy by $F_T(e)$. For $V=0$ the three conditional oscillator traces coincide after displacement. Thus
$$
 \min_i e_i-T\log 3-b\le F_T(e)\le\min_i e_i .
$$
The upper bound uses a single level as Gibbs trial state with its displaced thermal oscillators.

A uniform comparison of two baths with weights measures $\mu,\nu$ is
$$
 |F_T^\mu-F_T^\nu|\le
 |\mu(1)-\nu(1)|+\tfrac12\|K_\mu-K_\nu\|_{L^1(\mathbb R)},\quad
 K_\mu(t)=\int \omega e^{-\omega|t|}\,\mu(d\omega),
$$
where $\mu(1)$ means total mass. To see this, use the union of the modes and interpolate their weights linearly. Differentiating the counterterm gives the mass derivative times $\langle D^2\rangle$. The derivative of a linear coupling is contracted once with the interaction, giving
$$
 -\tfrac12\int_0^\beta
 \sum_{k\in\mathbb Z}(K_\nu-K_\mu)(s+k\beta)
 \langle D(s)D(0)\rangle\,ds .
$$
Here $s$ denotes imaginary time. In detail, expand the normalized thermal trace in the bounded hopping $V$. Each closed path has piecewise constant force $D(s)$ with values in $[-1,1]$. On each path the thermal oscillator contraction exponent is half the double integral of the two forces against the periodized kernel, minus the counterterm integral. This follows by time ordering linear creation and annihilation operators, whose commutator is scalar, and taking the Gaussian thermal expectation. The row integral of the kernel is twice the mass, so the combined exponent is nonpositive by the square-difference identity. Absolute path weights and differentiated series are summable at every finite $\beta$ by the ordered factorial bound. One derivative inserts the two diagonal observables, and time translation cancels the factor $1/\beta$. The path weights may be signed. The bound uses instead the spectral trace $0\le\langle D(s)D\rangle\le\langle D^2\rangle\le1$, by weighted arithmetic-geometric mean on the two Boltzmann factors. This proves the estimate independently of the bath size and temperature.

Discard frequencies below $h$ and above $W$, and group the rest into log-frequency intervals of length at most $h$, putting their exact masses at any point of the same interval. The derivative of $\omega e^{-\omega|t|}$ in log frequency has $L^1$ norm at most four. The elementary uniform error is therefore
$$
 \eta=2R(h+e^{-W})+2Rh .
$$
This defines the continuum free energy, and also follows from the same finite-temperature path expansion for the continuum Gaussian kernel. It avoids a unitary infrared displacement in the infinite bath. At fixed $T>0$ all level derivatives pass to the limit by the same path bound on compact sets, since level derivatives insert bounded occupation times.

## 2. Zero-temperature error

Let $E$ be the finite-mode ground energy. Set $Z_b(1)=\prod_j(1-e^{-\omega_j})^{-1}$. For $T\le1$,
$$
 |F_T-E|\le T[b+\log3+\log Z_b(1)] .
$$
The lower trace bound uses the ground term alone. For the upper bound use $\operatorname{Tr}e^{-\beta H}\le e^{-(\beta-1)E}\operatorname{Tr}e^{-H}$ and the bounds of section 1 at temperature one. Thus the ground energies are uniformly Cauchy by section 1 and have a concave limit $F_0$. In particular
$$
 \|F_T-F_0\|_\infty\le2\eta+T[b+\log3+\log Z_b(1)] .
$$
Choose $W=|\log T|$ and $h=\sqrt T(1+|\log T|)$ for sufficiently small $T$. Use at most $1+\log(W/h)/h$ modes, each contributing at most $\log(2/h)$ to the logarithm of the free partition function. The resulting error is $O_\alpha(\sqrt T(1+|\log T|))$. The limit is taken in the order required in the question.

## 3. A uniform inverse response estimate

Pointwise strict concavity at positive temperature would not suffice to control the limiting maximizer. For a real traceless unit vector $v$ let $A=\operatorname{diag}v$, $U=\operatorname{Var}(A)$, $C=\langle[A,[H,A]]\rangle$. Then
$$
 -\partial_v^2 F_T\ \ge\ \frac{U^2}{3TU+C/4},
 \qquad 0\le C\le4b .
$$
Indeed the spectral measure on ordered pairs of eigenstates with weights $(p_i+p_j)|A^\circ_{ij}|^2/2$ has mass $U$, with $p_i$ the full Gibbs weights and $A^\circ$ centered. Write $w$ for the absolute energy difference. Differentiating the exponential under the trace gives susceptibility multiplier $2\tanh(\beta w/2)/w$ (limit $\beta$). The double commutator multiplier is $2w\tanh(\beta w/2)$. Since $\tanh x\ge x/(1+x)$ for $x\ge0$, susceptibility is at least the integral of $1/(T+w/2)$. Also $w(1-\tanh(\beta w/2))\le2T$. Jensen gives even the denominator $2TU+C/4$. The stated weaker bound follows. Only $V$ fails to commute with $A$. These arguments apply to finite oscillator collections by their discrete spectrum and bounded commutators, and the bound with $4b$ passes to the continuum.

Let $p$ be any interior probability vector. On the zero-sum plane $F_T(e)-p\cdot e$ attains its maximum by the bound at infinity. At every maximum the gradient is $p$, so $U\ge \min_i p_i$ by minimizing $\sum_i p_i(v_i-c)^2$ over $c$. This proves strict curvature there and uniqueness by concavity. Write $e_T(p)$ for the maximizer, $p_0=(1,1,1)/3$. On the radius $1/6$ ball about $p_0$ in the simplex and $T\le1$, the inverse function theorem gives
$$
 \|e_T(p)-e_T(p_0)\|_2\le K\|p-p_0\|_2,\qquad K=36(3+b).
$$
In particular $e_T=e_T(p_0)$.

For any unit $v$ in the plane put $p=p_0-sv$, $0<s\le1/6$. The supporting plane at $e_T(p)$ and maximality at $e_T$ imply
$$
 F_T(e_T)-F_T(e_T+rv)\ge sr-Ks^2,\qquad r\ge0.
$$
This gives a uniform quadratic drop for $r\le K/3$ by setting $s=r/(2K)$, then a linear drop. Maximizers stay bounded by section 1. Every cluster point maximizes $F_0$ and inherits the same drop, proving uniqueness. For a uniform function error $\xi$ relative to $F_0$ the maximizing argument moves by at most $\sqrt{8K\xi}$ when $\xi<K/72$. This proves the cooling estimate and also supplies a discrete-bath error test by including the extra quadrature error in $\xi$.

## 4. A check at the frustrated endpoint

At $\alpha=0$ the limiting shifted vector is $(-1/10,1/20,1/20)$. At this point the electronic matrix plus $3I/20$ equals $rr^T/20$ for $r=(1,2,2)^T$. A positive semidefinite trace-one matrix supported in the ground plane is obtained by dividing the unit-diagonal Gram matrix with entries $G_{12}=G_{13}=-1/4$, $G_{23}=-7/8$ by three. Its principal minors are nonnegative and $Gr=0$. It has uniform diagonal, so its energy upper bounds the minimum eigenvalue at every zero-sum tuning by the same $-3/20$. This certifies optimality although the ground eigenspace is degenerate.

In fact the fixed limiting Hamiltonian has zero-temperature canonical populations $(4/9,5/18,5/18)$ from half the ground projector. The finite-temperature tuning has a computable linear correction. By exchange symmetry of states two and three write $e_T=e_*+(a,-a/2,-a/2)$. The antisymmetric ground vector $(0,1,-1)/\sqrt2$ retains its zero population on site one. The symmetric ground vector $(4,-1,-1)/\sqrt{18}$ has population $8/9$ there at $a=0$. The two branches are simple within their respective symmetry sectors and their energy difference (symmetric minus antisymmetric) is $4a/3+O(a^2)$ by first-order differentiation. The third state stays separated. Since the symmetric low branch must have limiting probability $3/8$, its energy difference divided by $T$ tends to $\log(5/3)$. Hence $a/T\to(3/4)\log(5/3)$. The distinction between the orders of tuning and cooling already occurs at this soluble endpoint.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [record](check_output.txt) checks the exact endpoint, finite-temperature tuning and response against derivatives in a truncated example. No truncated bath is used to infer a phase boundary.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
