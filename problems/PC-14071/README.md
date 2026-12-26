# PC-14071 · An activated heat-conductivity theorem for a resonant spinon collision model

**Conditional answer.** I obtain matching low-temperature bounds in a two-body kinetic theory with a sine band, including the algebraic factor multiplying the activation exponential. The result controls the *inverse* collision operator. Counting rare events or evaluating one trial decay rate alone would not give the upper bound. With a nonsingular collision density at the band maximum the result, in the conventional thermal-gradient normalization, is
$$
            \kappa_{\rm kin}(T)\asymp h^{-2} T^{3/2} e^{v/T}.
$$
More generally the power is $3/2-p$ for a specified soft-transfer power $p$. Thus a family of regular collision theories of this type **cannot** produce a leading power of $T$ alone, even with a continuously varying scattering power.

This is not a derivation of that collision theory from the staggered XXZ chain. In particular, the fixed-field chain may change the band and the allowed transitions. The hypotheses below are additional physical input, not consequences of the Luttinger parameter. The lattice Kubo asymptotic remains unresolved.

## 1. Why a momentum change matters

In the half-filled chain a translation by two is a symmetry. The staggered term transfers momentum $\pi$ modulo $2\pi$. Around the two Jordan–Wigner Fermi points $\pm\pi/2$ resolve each momentum as a Fermi point plus a small deviation $q_i$. For any number-conserving event, the difference of the Fermi-point sums is an integer multiple of $\pi$. Therefore if the sum of the absolute deviations on both sides is less than $\pi$, the additive deviation momentum is unchanged. This is an exact kinematic rule, independent of the number of legs. It does not by itself control a thermal state with an extensive number of low-energy excitations.

The corresponding continuum obstruction is that every spatially homogeneous local term in the low-energy Hamiltonian, including commensurate vertex operators, commutes with the generator of continuous translations in that description. The integral of its commutator is an integrated derivative. In a linearly dispersing theory the heat current is $v^2$ times the deviation momentum. Projecting onto that slow direction matters even if band curvature lets a part of the current decay. The charge-current exponent in [Huang, Karrasch and Moore](https://arxiv.org/pdf/1212.0012) cannot simply be carried over. See also the formulation in [the spin-chain review](https://arxiv.org/pdf/2103.01976), the momentum obstruction in [Rosch and Andrei](https://arxiv.org/abs/cond-mat/0002306), and the activated mechanisms in [Shimshoni, Andrei and Rosch](https://arxiv.org/abs/cond-mat/0304641) and [Matveev and Andreev](https://arxiv.org/abs/1107.4116). The latter mechanisms concern different models. Here the proof uses a finite-transfer collision integral without first expanding it into momentum diffusion.

## 2. Precisely specified conditional model

Use a scalar band $E(x)=v\sin x$, $0\le x\le\pi$, with $v>0$ fixed. This is motivated by the zero-field spinon dispersion, see [the two-spinon calculation](https://arxiv.org/abs/1012.3554). No truncation to a finite set of thermally occupied modes is made. Write $w_T(x)=n(x)(1-n(x))$, $n(x)=(1+\exp(E(x)/T))^{-1}$. The estimates use only $w_T\asymp e^{-E/T}$ and reflection symmetry. For real odd disturbances $f(\pi-x)=-f(x)$ put
$$
 \mathcal J_T(f)=\int_0^\pi E E' w_T f\,dx,\qquad
 \kappa_{\rm kin}=T^{-2}\sup_f
           \frac{\mathcal J_T(f)^2}{\mathcal D_T(f)} .                  \tag{1}
$$
One may take bounded measurable trial functions with nonzero dissipation. The result extends by completion. This is the variational formula for a symmetric linearized Boltzmann model, with heat flux driven by a temperature gradient. A response convention with one less inverse temperature multiplies it by $T$.

Admit two-in, two-out processes conserving energy and momentum modulo $\pi$. At equal momentum sums strict concavity gives permutations only. Otherwise order the pairs so their sums differ by $+\pi$ from incoming to outgoing. They can be written
$$
 (x,a)\longrightarrow (y,\pi-b),\qquad y=x+d,\quad a+b=d,\qquad
 \sin a-\sin b=\sin y-\sin x .
$$
On $0<x<y<\pi$, the solution is
$$
 a=d/2+\arcsin[\tan(d/2)\cos((x+y)/2)],\qquad b=d-a .
$$
Both are in $(0,d)$ because $|\cos((x+y)/2)|<\cos(d/2)$. For example, use incoming larger $x$ and outgoing smaller $y$ for a canonical ordering. The relation then implies $d\le\pi/2$. The defect and energy cost are
$$
 F_f=f(x)-f(y)+f(a)+f(b),\qquad \mathcal E=v(\sin x+\sin a).
$$
Let $\mathcal D_T$ be comparable, with fixed positive constants, to
$h^2\int e^{-\mathcal E/T}|F_f|^2\,d\Lambda$.
The nonnegative measure $\Lambda$ on collisions is finite and $T$ independent. Ordinary Fermi occupation and blocking factors have this exponential comparison. State counting, the energy Jacobian and matrix elements are part of $\Lambda$.

Use these two regularity conditions.

1. On the central chart $\pi/3\le x\le2\pi/3$, $0<d<d_0$, for some sufficiently small fixed $d_0$, the density with respect to $dx\,dd$ is bounded above and below by positive constants times $d^p$, $p>-1$. Here the canonical ordering applies. There is no singular part in this chart.
2. For each of $r=\pi/6,5\pi/12$ choose $\eta_r>0$ small enough that $\sin r+\eta_r<1$, with $\sin(\pi/6)+\eta_{\pi/6}<\sin(\pi/3)$. On $0<x<y<r,\ y-x<\eta_r$ use the **labeled** pairs as displayed, including $x<a$ if necessary. Require $\Lambda$ to dominate the pushforward of $k_r(x,y)\,dx\,dy$, up to constants, with $k_r$ bounded below on interior compact sets and with the same property up to $y=r$ away from the diagonal and $x=0$. For $y$ in a fixed small interval within $(0,\eta_r)$ and $x$ sufficiently small require $k_r(x,y)\ge c x^\beta$, $0\le\beta<3$. All lower bounds may depend on the fixed intervals. Multiplicity of the label parametrization is bounded. This is a condition on actual collision weights, including any soft zeros.

The conditions are nonempty. For example use constant density in the canonical chart for every collision. On changing which incoming point is called $x$ at fixed $y$, the Jacobian $|\partial_x a|=(\cos x+\cos b)/(\cos a+\cos b)$ on the specified low chart stays away from zero. This example has $p=\beta=0$.

**Result.** Under these assumptions, with constants allowed to depend on the fixed parameters,
$$
 c h^{-2} T^{3/2-p}e^{v/T}\le \kappa_{\rm kin}(T)
              \le C h^{-2} T^{3/2-p}e^{v/T}.                            \tag{2}
$$

## 3. Lower bound from a smoothed momentum

Let $q(x)=x$ for $x<\pi/2$ and $q(x)=x-\pi$ for $x>\pi/2$. Smooth the jump by linear interpolation between its values at $\pi/2\pm\sqrt T$, preserving oddness. Call the result $f_T$. Its current is comparable to $T^3$ by the two endpoints. The slope of the trial function costs at most $C/\sqrt T$ in the central layer.

A process with nonzero folded momentum defect has an incoming or outgoing pair whose sum of absolute folded momenta is at least $\pi/2$. Using $\sin x\ge 2|q(x)|/\pi$, its energy is at least $v$. Equality requires a mode at the band maximum and a zero-energy partner on each side, by the strict inequality in the interior of each half band. If the defect comes only from smoothing, a mode already lies within $\sqrt T$ of the maximum, so the same characterization holds at limiting energy $v$ as $T\downarrow0$. In either case the momentum-sum jump fixes the partners at 0 on input and $\pi$ on output. Thus outside a neighborhood of the central chart at $d=0$ all contributing processes have cost at least $v+c$ for sufficiently small $T$, by compactness of the closed ordered collision set.

In that chart $a,b\asymp d$ and $F_{f_T}$ vanishes unless $|x-\pi/2|\le\sqrt T+d$. On this strip,
$$
 |F_{f_T}|\le C d/\sqrt T,\qquad
 \mathcal E\ge v+c d-C T
$$
by decreasing $d_0$ if necessary. Hence
$$
 h^{-2}\mathcal D_T(f_T)
 \le C e^{-v/T}\int_0^{d_0}(\sqrt T+d)d^{p+2}e^{-cd/T}\frac{dd}{T}
          +C e^{-(v+c)/T}
 \le C' T^{p+5/2}e^{-v/T}.                                              \tag{3}
$$
Using a discontinuous folded momentum instead loses a square root of $T$.

## 4. Low-energy rigidity with soft endpoints

For either low chart define
$$
 B_r(f)=\int_{0<x<y<r,\ y-x<\eta_r}|F_f|^2 k_r\,dx\,dy .
$$
I claim
$$
 \inf_{\ell\in\mathbb R}\int_0^r x^\beta|f(x)-\ell x|^2 dx\le C_r B_r(f).
                                                                         \tag{4}
$$
It is enough that the weight bound near zero holds for one interval of $y$. For this proof retain a bounded subweight of $k_r$ satisfying the same lower bounds.

**Kernel.** If the defect vanishes, $f$ has a smooth representative on the interior. Indeed at fixed $x>0$ average the identity for $f(x)$ over $y$ just above $x$, using a compact smooth probability density. The other arguments are $y,a,b$. For $y$ sufficiently close to $x$, the derivatives of $a,b$ with respect to $y$ are close to $(1+\cos x)/2,(1-\cos x)/2$, both positive. Change variables to obtain smooth kernels supported away from zero. The equation now holds everywhere inside by continuity.

At small $x$ and fixed small $y>0$ one has
$$
 b(x,y)=c_y x+O(x^2),\qquad c_y=\tan^2(y/2),\qquad
 f(x)+f(b(x,y))=f(y)-f(y-x-b(x,y))=O_y(x).
$$
In fact $f(x)=O(x)$. Fix small $y_0$ and apply the relation twice with the same $y_0$. The twice-composed small argument equals $b(x,y_1(x))$ with $y_1(x)$ in a compact interval around the positive solution of $c_{y_1}=c_{y_0}^2$, by continuity and strict increase of $c_y$. Applying the relation directly at $y_1(x)$ gives the opposite sign on that term, proving the bound. Subtract $f'(y_0)x$ from $f$. The new right side is $O(x^2)$ by Taylor expansion at $y_0$. Iterating down the contraction $b(x,y_0)$ gives $f(x)=f'(y_0)x+O(x^2)$. Sending $y\downarrow x$ at any interior point in the defect identity now gives the same derivative $f'(y_0)$ everywhere. Thus only the linear mode survives.

**Gap.** Otherwise choose a sequence orthogonal to $x$ in the displayed weighted space with unit norm and defect integral tending to zero. It has a weak limit, which is a kernel vector by local changes of variables on interior patches. The maps to $a,b$ are submersions there, as is seen from
$a_y=(\cos y+\cos b)/(\cos a+\cos b)$ and $b_x=(\cos x-\cos a)/(\cos a+\cos b)$, or the other partial derivatives. Hence the limit is zero. The preceding averaging identity has a compact integral operator on each patch, so convergence is strong away from zero. Up to $r$ use the identity for $f(y)$ averaging over $x$ just below $y$. The corresponding two derivatives tend to the negatives of $(1\pm\cos y)/2$. Finitely many patches cover each $[\epsilon,r]$.

No norm can escape to zero. On a fixed interval of small $y$ from assumption 2 choose $x_0$ so small that $0<b_x\le c_*<1$ uniformly on $(0,x_0)$ and $b(x_0,y)$ is bounded below. In the $x^\beta dx$ norm on this interval the term $f(b(x,y))$ has squared norm at least
$c_*^{-1-\beta}\int_0^{b(x_0,y)}z^\beta|f(z)|^2\,dz$.
Its lower limit exceeds one. The norm of $f(x)$ is at most one, and the two remaining terms tend to zero after integration in $y$ since $a,y$ stay away from zero with regular changes of variables. This contradicts small defect by the reverse triangle inequality, proving (4).

## 5. Upper bound by resistance through the band maximum

Write $Q=h^{-2}\mathcal D_T(f)$ and use $r_s=\pi/6$, $r_l=5\pi/12$, $\theta_i=\sin r_i+\eta_{r_i}$. By (4) there is a common slope $\ell$ such that
$$
 \int_0^{r_i}x^\beta|f(x)-\ell x|^2 dx
     \le C e^{v\theta_i/T} Q,\quad i=s,l .                              \tag{5}
$$
Use the small-interval slope first and compare both best slopes on their overlap. All participating legs in the low-chart estimates have the same sign convention as in (4). On the right side of the band the approximation is $\ell(x-\pi)$ by oddness.

Define $u(x)=f(x)-\ell x$ on the entire band. On $I=[\pi/3,2\pi/3]$, restrict $d$ to $[T,2T]$. Both $a$ and $b$ are comparable to $T$, with derivatives in $d$ bounded above and below by positive constants. Set $w=e^{-v\sin x/T}$. By the central lower bound and (5),
$$
 \int_I w(x)\int_T^{2T}|u(x+d)-u(x)|^2\,dd\,dx\le C T^{-p}Q.           \tag{6}
$$
Indeed $\mathcal E-v\sin x=O(T)$. The cost of replacing $f(a)+f(b)$ by $\ell d$ on the left is at most $C e^{-v(\sin(\pi/3)-\theta_s)/T} T^{-\beta}Q$, negligible for any fixed $p$. This uses the **smaller** of the two rigidity intervals.

Take a smooth nonnegative density $\rho$ supported in $(1,2)$ and put $U(x)=\int\rho(z)u(x+Tz)\,dz$. Cauchy–Schwarz in (6), subtracting $u(x)$ when differentiating because $\int\rho'=0$, gives
$$
 \int_I w |U-u|^2\le C T^{-p-1}Q,\qquad
 \int_I w |U'|^2\le C T^{-p-3}Q.
$$
The resistance integral $\int_I w^{-1}dx\le C\sqrt T e^{v/T}$ follows from the quadratic drop of $\sin x$ away from its maximum. Thus
$$
 (\operatorname{osc}_I U)^2\le C T^{-p-5/2}e^{v/T}Q .
$$
In fixed subintervals strictly within $(\pi/3,r_l)$ and $(\pi-r_l,2\pi/3)$ the means of $U$ differ from zero and $-\pi\ell$, respectively, by at most $C e^{v\theta_l/(2T)}\sqrt Q$ by (5). This uses the **larger** interval and still has $\theta_l<1$. Comparing those means controls $|\ell|^2$ by the same bound as the squared oscillation.

On the two outer regions $|\mathcal J_T|$ is bounded by $C T^3|\ell|+C e^{v\theta_l/(2T)}\sqrt Q$ using (5) and $\int_0^{r_l} x^{2-\beta}dx<\infty$. In the center the estimates for $U$, $U-u$ and $\ell$ bound $\|f\|_{L^2(I)}$ by a fixed inverse power of $T$ times $e^{v/(2T)}\sqrt Q$. Its overlap costs the extra factor $e^{-v\sin(\pi/3)/T}$. Combining and using $\theta_l<1$ proves
$$
 |\mathcal J_T(f)|^2\le C T^{6-p-5/2} e^{v/T} Q.
$$
This gives the other side of (2). In particular the estimate does not assume that the single smoothed momentum trial is a true eigenfunction.

## 6. What would be needed for the microscopic conductivity

The proof identifies a specific test for a proposed spinon kinetic reduction. Check the collision strength for one excitation near the band maximum exchanging momentum of order $T$ with a soft partner. Separately check whether low-band events control a common slope with a weight less singular than the threshold $\beta=3$ in (4). A very weakly scattered low-energy sector, other species, dressing of the dispersion, or a new channel bypassing the activation cost can invalidate the reduction. The translation selection rule alone neither establishes the scalar kinetic description nor proves these bounds on matrix elements. In particular an estimate perturbative in $h$ need not be uniform as $T\downarrow0$. A test at fixed small $h$ must resolve rates as small as the predicted exponential before fitting any exponent to the whole Kubo integral.

The [checks](check.py) verify the exceptional endpoint map and scattering chart, the permutation sorting and the activation of the folded defect. Independent quadrature on a constant-density model resolves the smoothed trial layer and the resistance integral after analytically factoring out the large exponential. See [output](check_output.txt). No lattice Kubo numerical estimate is inferred.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
