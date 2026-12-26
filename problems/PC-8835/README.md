# PC-8835 · A finite entropy-threshold test for the four-wave explanation of mixed FPUT scaling

## Result and limits

Write $\delta=\beta-2\alpha^2/3\ne0$. I obtain a **conditional exponent two** and a test of a proposed source of corrections. The main step concerns the nonlinear four-wave equation. Starting from the specified low band, its upper-half entropy indicator must exceed $1/2$ at finite rescaled time under two nonconcentration conditions below. No approach to the constant equilibrium, entropy-production gap, finite phonon number or uniform positive initial spectrum is assumed. This last distinction matters because the low-band data have infinite continuum phonon number and zero energy on most of the zone.

For the microscopic mixed chain this conclusion requires a kinetic approximation on a sufficiently long **fixed** interval of $\tau=C\delta^2\varepsilon^2 t$, with control of the actual energy and entropy observable. I do not prove this approximation. A separate calculation shows that a Gaussian projection of the entire excess force over Toda has the wrong sign to explain the excess exponent near zero for $|\alpha|=1,\beta=2$. Neither calculation attributes the observed $9/4$ fit to a demonstrated mechanism.

[Benettin and Ponno, §§2–3](https://www.math.unipd.it/~ponno/docs/Lavori/Articoli/JSP11.pdf) use the crossing time for each choice of phases before averaging. The effective perturbation comes from [Fu, Zhang and Zhao](https://arxiv.org/abs/1901.04245) and the question about its residual energy dependence is discussed in [Fu et al., §5](https://arxiv.org/pdf/2603.23347). [Vassilev and Wu](https://arxiv.org/abs/2605.19308) treat a pure quartic problem on a different size and time scaling, reaching two thirds of the kinetic exponent in their time bound. Their result does not supply the approximation needed here. The nonlinear argument below concerns an initially empty upper band, a different observable and state from the linear-response current in PC-7149. The localization mechanisms of PC-8838 are absent.

## 1. On-shell cancellation

In the usual periodic reflection of the fixed-end displacements, stretches extend evenly about each end bond midpoint. In stretch coordinates the Fourier equation has nonlinear acceleration $-\omega_k^2 [\alpha(r^2)_k+\beta(r^3)_k]$, $\omega_k=2|\sin(k/2)|$. For three incident signed-frequency waves, choose lifts $a_i=k_i/2\bmod\pi$ so that $\nu_i=2\sin a_i$. For a generic energy-transferring quartet, the output has $|\sum\nu_i|=2|\sin(\sum a_i)|$ and no oppositely cancelling pair. Eliminating each nonresonant quadratic response at its driving frequency changes the symmetric cubic force coefficient to
$$
 \beta-\frac{2\alpha^2}{3}\sum_{i<j}R_{ij},
 \qquad R_{ij}=\frac{\omega_{k_i+k_j}^2}{\omega_{k_i+k_j}^2-(\nu_i+\nu_j)^2}.
$$
Indeed the driven stretch correction from a pair is $-\alpha R_{ij}$ times its ordered product. Inserting it on either leg of the quadratic term and averaging over three pairings gives the formula. Off the exceptional zero modes and pair cancellations,
$$
 R_{ij}=-\frac{\cos^2((a_i+a_j)/2)}{\sin a_i\sin a_j},
 \quad
 \sum_{i<j}R_{ij}
 =1-\frac{\sum_i\sin a_i+\sin(\sum_i a_i)}{2\prod_i\sin a_i}.
$$
The branch $\sin(\sum_i a_i)=\sum_i\sin a_i$ requires some $\sin((a_i+a_j)/2)=0$ by the three-angle identity. Thus the nontrivial branch gives exactly $\sum R_{ij}=1$. In particular there is no residual small factor of acoustic momentum in this normalized coefficient. This is an on-shell identity. Near zero the individual denominators can be small, and it does not justify a uniform change of microscopic variables.

## 2. The nonlinear kinetic criterion

Work on the circle $-\pi<k\le\pi$ with normalized measure. Let $F=\omega n$ be the even spectral energy density normalized to mean one. The initial data are $10$ on $|k|<\pi/10$ and zero elsewhere. Denote by $d\nu$ the collision measure with the two delta constraints
$$
 k_1+k_2=k_3+k_4\bmod 2\pi,\qquad
 \omega_1+\omega_2=\omega_3+\omega_4
$$
on the **nontrivial** branch, omitting pair permutations. Write $d\nu=dk_1\,d\nu_1/(2\pi)$, absorbing a constant in $\tau$. The standard resonant four-wave model in energy variables reads
$$
 \partial_\tau F_1=\omega_1\int F_1 F_2 F_3 F_4\,\Delta g\,d\nu_1,\qquad
 g_i=\omega_i/F_i,\quad\Delta g=g_1+g_2-g_3-g_4 .
 \tag{1}
$$
Use the cubic expansion of the product at zeros. The squared interaction includes one factor of each frequency, cancelled by converting the product of four occupations to the energy variables. The collision measure is finite. In the conventions of [Lukkarinen and Spohn, §§2 and 4](https://arxiv.org/pdf/0704.1607), its one-site density is proportional to $W(k)/\omega_k^2$, of order $|k|^{-1/3}$ at zero and bounded away from zero momentum on compact subsets. In particular $\omega_k\nu_k(1)$ is bounded. Local evolution in bounded densities follows by a cubic Lipschitz estimate, and nonnegativity by the gain and loss decomposition.

**Criterion.** Consider a global nonnegative solution bounded on every compact time interval. It suffices that

1. $F(\tau)\log(1+F(\tau))$ is uniformly integrable in momentum over all late times, for instance from a uniform bound on the $L^{1+\rho}$ norm for some $\rho>0$.
2. The upper limit as $\tau\to\infty$ of the **mean** $F$ on $0.99\pi<|k|\le\pi$ is at most 10.

A global bound of 10 would imply both, but is not needed. These are sufficient hypotheses, not an a priori estimate for (1).

For the upper half $H=\{|k|\ge\pi/2\}$ write $\langle\cdot\rangle_H$ for its normalized mean and put
$$
 m=\langle F\rangle_H,\quad \ell=\langle F\log F\rangle_H,\quad
 \xi=m^2\exp(-\ell/m),
$$
with $\xi=0$ at $m=0$. Here $m$ is twice the upper energy fraction, and the other factor in $\xi/m$ is the entropy evenness. Evaluate these formulas on the spectrum averaged over $[\mu\tau,\tau]$ with any fixed $0\le\mu<1$. Then
$$
 \liminf_{\tau\to\infty}\xi\ \ge\
 (1.4)^2 e^{2-3.32}>1/2 . \tag{2}
$$
Thus the threshold is reached at a positive finite scaled time. The proof works for that specific threshold without requiring convergence of the entire distribution.

## 3. From a band with vacuum to a finite entropy budget

The loss rate in (1) is bounded on each finite time interval. Hence the initial occupied band retains a positive lower bound there. Suppose the known positive interval for both signs extends to $a$. For $a\le K\le\min(2a,\pi)$ use incoming modes $p=q=(K-r)/2$ and outgoing $K,-r$, solving
$$
 2\omega((K-r)/2)=\omega(K)+\omega(r).
$$
The left minus right is strictly decreasing on $0<r<K/2$, positive at zero and negative at $K/2$. For the last sign use $2\sin(K/8)<\sin(K/2)+\sin(K/4)$ for $0<K\le\pi$. Thus all three other modes are strictly inside the positive interval. Keeping $K$ fixed, varying $p$ and solving for $r$ gives a positive-measure gain patch. The derivative of the mismatch in $r$ at fixed $p$ is $-\omega'(q)-\omega'(r)<0$. One can move slightly off $p=q$ so all three projections vary. At the zone seam use the smooth branch of the periodic dispersion near $\pi$. A finite covering and the integrated gain inequality give a uniform positive lower bound on the enlarged band after any positive delay. Four enlargements suffice. Thus on any interval $0<t_0\le\tau\le T<\infty$ the logarithm is bounded.

Conservation of mean energy follows from the frequency constraint. Symmetrization gives
$$
 \frac{d}{d\tau}\int\log F=\frac14\int\prod_{i=1}^4 F_i\,(\Delta g)^2\,d\nu=:\mathcal D(F).
$$
The left functional is bounded above by zero, so total production after $t_0$ is finite. Since $\log^+ F\le F$, the integrals of $\log^- F$ stay bounded as well. This argument never uses $\int F/\omega$, which diverges for the given initial state.

## 4. Compactness when the entropy production vanishes

Take any sequence $\tau_j\to\infty$ with $\mathcal D(F_j)\to0$. Write $g_j=\omega/F_j$. On compact momentum arcs away from zero there is a subsequence on which $g_j$ converges in $L^1$. The following details address possible small denominators in this statement.

* For each fixed nonzero $K$ take the patch in §3 without requiring an occupied interval. Choose $p\ne q$ close to the symmetric point. At fixed $K$ the derivatives of $r,q$ in $p$ are $(\omega'(p)-\omega'(q))/(\omega'(q)+\omega'(r))$ and $-1-\partial_p r$, both nonzero. On a small rectangle with coordinates $(K,p)$ the three partner momenta are smooth and have nonvanishing $p$ derivatives. The collision density is smooth and bounded above and below by positive constants there.
* The set $F_j<\eta$ has measure at most $C/|\log\eta|$. Thus, uniformly for each $K$ on that rectangle, on at least half the $p$ interval the three partner densities exceed $\eta$ for a sufficiently small fixed $\eta$. Where $g_j(K)>12/\eta$, on these partner points $|\Delta g_j|\ge g_j(K)/2$. The production integrand there dominates a constant times $g_j(K)$ because $F_j(K)g_j(K)=\omega(K)$ is bounded below. It follows that the $L^1$ norm of the tail above a fixed cutoff tends to zero on the $K$ interval. Finite coverings give this on every compact arc away from zero.
* On a smaller such rectangle all four $g_j$ are uniformly integrable in its two variables, by the projection bounds and the preceding tail estimate applied also to the other arcs. On the region where all four are below a fixed sufficiently large cutoff, the product of the four $F_j$ is bounded below. Hence $\Delta g_j\to0$ in $L^1$ there. The remaining set has vanishing measure and contributes $o(1)$ by uniform integrability.
* Average this approximate linear identity against a fixed smooth compactly supported density in $p$. The three partner terms are integral operators with smooth kernels in $K$ and partner momentum by a change of variable. They map bounded local $L^1$ sets to equicontinuous functions on a smaller arc. This proves the asserted compactness by extraction. Using a countable exhaustion, the limit $g$ has a smooth version on the punctured circle.

The same reasoning, or almost-everywhere convergence and Fatou's lemma, gives the collision-invariant identity for the limit. Indeed the single-slot marginals of $\nu$ are absolutely continuous. On the punctured circle $g>0$ almost everywhere since $\int F_j=1$. All regular nontrivial patches carry positive density, and trivial pair permutations satisfy the identity automatically. Singularities and any zero leg have zero surface measure on the nontrivial branch.

For completeness, $g$ cannot hide a nonintegrable singularity at zero. For fixed $q\in(0,\pi)$ use incoming $p,q$ and outgoing $p+q+r,-r$ with $p>0$ small. The frequency relation gives a smooth $r(p)$ with $r(0)=0$ and
$$
 r'(0)=\frac{1-\cos(q/2)}{1+\cos(q/2)}\in(0,1).
$$
Evenness and smoothness away from zero give $|g(p)-g(r(p))|\le C p$. The equality holds pointwise by continuity on the regular patch. Iterate the inverse of $r$ until reaching an interval separated from zero. The sum of the arguments is bounded by a geometric series, proving boundedness near zero.

[Lukkarinen and Spohn, Theorem 2.2](https://arxiv.org/pdf/0704.1607) now implies $g=a+b\omega$. The subsequence $F_j$ converges in $L^1$, and $F_j\log F_j$ also converges in $L^1$, by the first nonconcentration condition. In particular the limit has mean one. Positivity forces $a\ge0$, and integrability excludes a zero of $a+b\omega$ at the top of the band. With $y=(\pi-|k|)/2$ the only possible limits are therefore
$$
 F_u=B(u) h_u(y),\qquad
 h_u(y)=\frac{\cos y}{\cos y+u(1-\cos y)},\qquad
 B(u)=\left(\frac2\pi\int_0^{\pi/2}h_u(y)\,dy\right)^{-1},\quad u\ge0 .
$$
The parameter $u=a/(a+2b)$ is allowed to exceed one. Excluding that case merely by invoking positive-temperature equilibria would lose an important possibility.

## 5. A linear inequality that survives time averaging

For the limiting profiles, $B(u)$ increases with $u$. The ratio of the profiles for larger and smaller $u$ is increasing with $|k|$. Thus the mass on any upper tail increases, including $m$. On the upper half the normalized profiles $F_u/m$ have the same ordering. Their squared means increase in the sense that $\langle(F_u/m)^2\rangle_H$ increases. This follows by integrating the difference of the two normalized profiles against their sum, an increasing function, and using the single crossing. In particular $R=\langle F_u^2\rangle_H/m$ increases. Jensen gives $\ell/m\le\log R\le\log B$.

The following loose bounds suffice.

| $u$ | $B(u)$ | $m(u)$ | extra bound |
|---|---|---|---|
| 1 | $\pi/2$ | $\sqrt2$ | |
| 16 | $<3.67$ | $>1.83$ | |
| 180 | $>10.30$ | | $R<5.71$ |

These are elementary one-dimensional integral bounds. For instance substitute $t=\tan(y/2)$ to obtain $h=(1-t^2)/(1+(2u-1)t^2)$, $dy=2\,dt/(1+t^2)$ with upper endpoint $1$ or $\sqrt2-1$. The included code certifies them by integer lower and upper rectangle sums for these decreasing integrands. At $u=180$, throughout the last percent of the spectrum, $F_u\ge10.30\,h_u(\pi/200)>10$. The second hypothesis and tail monotonicity therefore force $u<180$.

For the intervals $[0,1],[1,16],[16,180]$ respectively use $\log(\pi/2)$, $\log(3.67)$ and $\log(5.71)$ as upper bounds for $\ell/m$. Each is strictly less than $3.32-2.8/m$ at the corresponding lower bounds $m=1,\sqrt2,1.83$. This proves
$$
 \ell\le3.32m-2.8 . \tag{3}
$$
Every sequence with production tending to zero has a subsequence obeying this inequality in the limit. Thus for each $\eta>0$ violation by more than $\eta$ at sufficiently late times forces production bounded below by a positive constant. Those times have finite measure. The quantities $\ell,m$ are uniformly bounded in time. Averaging over $[\mu\tau,\tau]$ and using convexity of $x\log x$ yields (3) up to $o(1)$ for the averaged spectrum. Its upper mass cannot tend to zero along any subsequence because $\ell\ge m\log m$. Minimizing $m^2\exp(-3.32+2.8/m)$ over positive $m$ gives (2). At small times $\xi\le m\to0$ by bounded local evolution. This proves the criterion. The passage through (3) avoids assuming that the equilibrium parameter is the same along all subsequences.

## 6. Consequence for the mixed chain and a correction test

Suppose first that the microscopic window indicator in the thermodynamic-first limit converges in probability uniformly on each bounded interval of $\tau$ to this kinetic indicator, including control near $\tau=0$. By §§2–5 one can fix $0<c<C'<\infty$ with the limiting indicator below $1/2$ by a margin up to $c$ and above $1/2$ by a margin at $C'$. Thus the scaled first crossing lies between those constants with probability tending to one. This gives exponent two for typical times at fixed $\delta\ne0$. For a phase **mean** one additionally needs uniform integrability of the scaled crossing times or another upper-tail estimate. The result is an order bound, without a claim of convergence of the prefactor. If the residual $1/4$ were asymptotic, at least one step of this particular kinetic explanation would fail.

Here is an independent check on one possible source of an energy-dependent prefactor. Write $X$ for a Gaussian bond stretch of variance $v$. For the flat random-phase band with equal modal harmonic energies, this is the limiting initial law of a uniformly chosen bond with mean harmonic energy per bond $v$. The independent phase contributions are $O(N^{-1/2})$ for fixed $v$, and the variance is $v$ times the mean of $2\cos^2(\pi j(x+1/2)/N)$ over excited $j$. The oscillatory sum tends to zero away from the ends. This proves the one-bond limit by the triangular-array central limit theorem, with exponential integrability from bounded independent summands. The spatial mean energy also concentrates. For two typical uniformly chosen sites the corresponding covariance tends to zero by the same geometric sum applied to the sum and difference of their coordinates. The joint Gaussian limit and uniform moments then give vanishing variance for spatial averages. Consequently the low-density normalization in the thermodynamic limit is $\varepsilon=v+3\beta v^2/4$, including the quartic energy. A common amplitude adjustment to total energy can be made on the root near the harmonic value.

Let
$$
 A(X)= X+\alpha X^2+\beta X^3-
 \frac{e^{2\alpha X}-1}{2\alpha}.
$$
A natural static proxy for a rate is the variance of the residual stress above its constant, linear and quadratic Gaussian projections, divided by $v$. This corresponds to using the full excess force rather than a Taylor truncation as a measure of perturbation. It is **not** a Green–Kubo integral. The Hermite expansion, using $\exp(tX-vt^2/2)$ as generating function, gives
$$
 \begin{aligned}
 R(v)&=\frac1v\mathbb E|P_{\ge3} A|^2
 =6v^2\left(\beta-\frac{2\alpha^2}{3}e^{2\alpha^2v}\right)^2
 +\frac{e^{4\alpha^2v}}{4\alpha^2v}\sum_{m\ge4}\frac{(4\alpha^2 v)^m}{m!},\\
 \frac{R(v(\varepsilon))}{6\delta^2\varepsilon^2}
 &=1+\left(-\frac{3\beta}{2}
 -\frac{8\alpha^4}{3\delta}+\frac{4\alpha^6}{9\delta^2}\right)\varepsilon
 +O(\varepsilon^2).
 \end{aligned}
$$
At $|\alpha|=1,\ \beta=2$ the coefficient is $-19/4$. Hence the logarithmic slope of this rate starts **below** two. It is also below two to first correction if one uses harmonic energy for the horizontal axis. The script compares both projections directly by Gaussian quadrature and evaluates the secant for the energy endpoints in Fig. 2 of Benettin and Ponno. For this proxy, even retaining every higher Taylor term cannot explain a larger exponent at small energy. Dynamical line shapes, time correlations, the validity of replacing Toda variables by harmonic ones and the distribution of crossing times are not tested by this static calculation.

## Reproduction

Run `python -B -I -X utf8 check.py` with NumPy and SciPy and one BLAS thread. [Output](check_output.txt) contains the on-shell test, integral enclosures, entropy margin and the independent stress projection. [Research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
