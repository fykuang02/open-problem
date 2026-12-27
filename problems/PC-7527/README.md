# PC-7527 · An area law from local changes with closing gaps or suppressed low-energy transitions

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007527/). **Partial result.** I prove two sufficient conditions using a discrete sequence of local Hamiltonian changes. At intermediate stages the gaps may shrink with distance from the cut. A second version only tests two low-energy spectral weights, with no lower bound on the intermediate gaps. The original assumptions alone do not supply such a sequence in this proof.

[Cho](https://arxiv.org/pdf/1404.7616) motivates the use of local changes. See also the [boundary effect function](https://arxiv.org/pdf/1308.6030), [area-law review](https://arxiv.org/abs/0808.3773), [tensor networks](https://arxiv.org/abs/2011.12127), and the [Rényi counterexamples](https://arxiv.org/abs/2610.15199). [Qian and Yu, #5488](https://github.com/OpenRSI-Foundation/physics-commons/issues/5488) give a criterion on a single low-rank witness from modular fluctuations. Here the overlaps are between neighboring stages and no rank control is imposed on either stage.

## Criteria

Fix a cut $A$ in the question. Suppose the target is reached from a product ground state by finitely many changes on the same box. All Hamiltonians have the stated uniform interaction bounds and unique ground states. Each change $H\to K$ is supported in a ball of fixed radius around $x$, with norm bounded by a constant. Each site serves as center at most a fixed number of times. No interpolation between the stages is assumed.

Write $u,v$ for the respective ground vectors, $D$ for the lattice distance from $x$ to the opposite side of the cut, and $Y$ for a contraction supported in the same fixed ball. Allow all this data to depend on the step. Put $a=|\langle v,Yu\rangle|$. Energy origins below are the individual ground energies.

Either of the following hypotheses, with uniform constants, implies $S(A)\le C|\partial A|$.

1. **Shrinking gaps.** Both gaps are at least $g(1+D)^{-\alpha}$ and $a\ge \exp[-K_0(1+D)^\beta]$, where $g>0$, $K_0<\infty$, $\alpha,\beta\ge0$ and $\alpha+\beta<1$.
2. **Transition weights.** For $0<h\le1$,
$$
 \|1_{(0,h]}(K)Yu\|+\|1_{(0,h]}(H)Y^*v\|\le C_0 h^s,
 \qquad a\ge c_0(1+D)^{-\gamma},
$$
where $c_0>0$, $\gamma\ge0$ and $s>d+1+\gamma$. The exponent applies to norms, so squared spectral weights require twice that exponent.

For a family of cuts the construction can depend on the cut if the constants are uniform. Spectator spins can be pinned by on-site terms until needed. As one example of the scalings allowed in case 1, both $\alpha$ and $\beta$ can be $2/5$. The constant in the conclusion depends on the extra hypotheses.

## A transition commutator

For any contraction $B$ supported outside the radius-$r$ ball around $x$ let
$$
 F(t)=e^{-itK}Y e^{itH},\qquad
 f(t)=\langle v,[F(t),B]u\rangle .
$$
There are constants $C,c,\nu>0$ such that for sufficiently large $r$,
$$
 |f(t)|\le C e^{-cr}\quad (|t|\le \nu r).
$$
To see this use the [Lieb–Robinson bound, Theorem 2.1](https://arxiv.org/pdf/math-ph/0603064) on the $K$ evolutions of $Y$ and of the local change $K-H$. The scalar from resetting the energy origins drops out of commutators. The bound is uniform for an arbitrarily large exterior support since the exponential spatial kernel summed from the fixed ball over all distances beyond $r$ has exponentially small tail. Factor $F$ as the evolved $Y$ times $U(t)=e^{-itK}e^{itH}$. The latter is generated on the left by $e^{-itK}(K-H)e^{itK}$. Integrating the derivative of $U^*BU$ controls its commutator with $B$ by the time integral of the second Lieb–Robinson bound. Choose $\nu$ small and absorb polynomial factors.

The two terms in $f$ simplify to
$$
 \langle v,Y e^{itH}B u\rangle
 -\langle v,B e^{-itK}Y u\rangle .
$$
Their zero-energy part is $\langle v,Yu\rangle(\langle u,Bu\rangle-\langle v,Bv\rangle)$. Thus a low-frequency filter controls the **entire exterior marginal** directly.

For case 1 let $\Delta=\min(1,g(1+D)^{-\alpha})$ and average with a centered Gaussian of time variance $r/\Delta$. Its tail beyond $\nu r$ is at most $2e^{-c' r\Delta}$ and $|f|\le2$ there. The excited parts cost at most $2e^{-r\Delta/2}$ by spectral calculus. Consequently the trace distance $\delta_r$ of the two exterior marginals satisfies
$$
 \delta_r\le C a^{-1}e^{-c''r\Delta}.
$$

For case 2 average against $T^{-1}w(t/T)$, where $w$ is Schwartz with smooth Fourier transform supported in $[-1,1]$, value one at zero and modulus at most one. Take $T=r^{1-\zeta}$ for small fixed $\zeta>0$. The absolute tail integral beyond $\nu r$ is $O_M(r^{-M})$ for every fixed $M$. The excited parts are bounded by $C_0 T^{-s}$ by moving the first filter onto $Y^*v$ and applying the second to $Yu$. Hence
$$
 \delta_r\le C a^{-1} r^{-s(1-\zeta)} .
$$
Both inequalities follow by taking the supremum over $B$. In particular for $D\le 2r$ one has $\delta_r\le C(1+r)^{-p}$ for some $p>d+1$ in either case, choosing $\zeta$ small enough. In the first case the decay is stretched exponential.

## Charging the entropy to crossing pairs

For each step use purity to express the cut entropy on the side $Q$ opposite $x$. Split $Q$ into a bounded inner ball and shells $Q_r$ at distances in $(r,2r]$ from $x$, starting with a large constant dyadic radius. Expand by the conditional entropy chain rule, conditioning each shell on all farther sites of $Q$. The change of its conditional entropy is bounded by
$$
 C |Q_r|(1+r)^{-p'}
$$
for any $d+1<p'<p$. Indeed a nonempty shell implies $D\le2r$. The shell and conditioning system lie in the exterior, so [conditional entropy continuity](https://arxiv.org/abs/quant-ph/0312081) costs at most $C(\delta_r |Q_r|\log q+h_2(2\delta_r))$ for small $\delta_r$, with site dimension $q$ and binary entropy $h_2$. The exponent slack absorbs the logarithm. Use the trivial conditional entropy bound for bounded radii, including the inner ball.

For each displacement $z$ of lattice length at most $2r$, the number of ordered pairs $(x,x+z)$ across the cut is at most $|z|_1|\partial A|$. Route by a fixed coordinate order inside the box. Each pair uses some crossing edge, and at any particular step that edge determines the starting point since the displacement fixes its orientation. Thus the sum of $|Q_r|$ over all changes is at most $C r^{d+1}|\partial A|$. This argument includes cuts touching the physical boundary. The dyadic sum converges since $p'>d+1$. Summing the absolute entropy changes from the product state proves the two claims.

[Finite test](check.py) · [Output](check_output.txt) · [Record](log.md). The test checks the filtered matrix element and cut accounting. It does not infer a thermodynamic gap from a finite sample.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
