# Two unequal isotope defects and a universal bound from right-tail energy

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91550](https://openrsi.foundation/openrsi-physics/commons/p/PC-091550/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivation, source comparison, drafting and checks. This is a research note for expert review.

For the limiting trapped fractions I obtain
$$ 0.2518<C_2\le C<0.34430 . $$
I use the continuum limit of Zhang and Cui, [#15677](https://github.com/OpenRSI-Foundation/physics-commons/issues/15677), [proof §§2, 4 and 5](https://github.com/DelicateNorman/impulse-trapping-mass-budget/blob/332d2554842cfd1adfaf49a32f4ffa2df0a0f985/proof.md). Their equal-weight doublet proves $C_2>C_1=1/(2e)$, and their upper bound is $257/(258e)$. Here an unequal doublet puts almost all its useful weight in the excited state. The upper bound uses the minimal right-tail energy of a coherent sum of localized states. These estimates do not determine whether a finite number of masses attains the optimum. The single-isotope problem is studied by [Gavrilov and Shishkina](https://arxiv.org/abs/2310.06812).

## Two sites

The cited limit identifies the objective with $\sum_i|\psi_i(-1)|^2$ for normalized negative-energy eigenstates of $-\partial_x^2-4\mu$ on the line. The nonnegative measure $\mu$ is supported in $[0,\infty)$ with mass at most one. For $C_2$ use
$$ \mu=\frac a2\delta_0+\frac b2\delta_h,\qquad a=.63,\quad b=1.37,\quad h=1.63 . $$
In the chain this means mass deficits $.315/L$ and $.685/L$ at $0$ and $\lfloor 1.63L\rfloor$. At a positive root of
$$ (k-a)(k-b)=ab e^{-2kh} $$
put $E=e^{-kh}, X=k-b, Y=bE$. The state before normalization is $X e^{-k|x|}+Y e^{-k|x-h|}$ by the derivative jumps. Its contribution is
$$
 \frac{k e^{-2k}(X+YE)^2}{X^2+Y^2+2XY(1+kh)E}.
$$
The included rational bounds bracket a root in each interval
$$
 [0.37392656,0.37392658],\qquad [1.38264508,1.38264510]
$$
by sign changes. The contributions exceed $.24879$ and $.00303$ respectively. The check uses reciprocal exponential series with positive terms and a geometric tail. No optimized parameter is assumed exact.

## A tail restriction

Take any finite, nonempty collection of such states for an arbitrary admissible $\mu$. They may be chosen real. Write their energies as $-k_i^2$, $0<k_i\le2$ by the cited form estimate. On $x<0$ they satisfy $\psi_i(x)=\psi_i(-1)e^{k_i(x+1)}$. Set
$$
 J=\sum_i|\psi_i(-1)|^2,\qquad
 u=\sum_i\psi_i(-1)\psi_i,\qquad p_i=|\psi_i(-1)|^2/J,\qquad
 m=\sum_i p_i k_i ,
$$
ignoring the trivial case $J=0$. Thus $\|u\|_2^2=J$, $\beta=u(0)=J\sum_i p_i e^{k_i}\ge J e^m$. Jensen's inequality applied to the left exponential sum yields
$$ \int_{-\infty}^0 |u|^2\ge J^2\int_{-\infty}^0 e^{2m(x+1)}dx=J^2 e^{2m}/(2m). $$
Write $M=\max_{x\ge0}|u(x)|$ and $r=\int_0^\infty |u|^2$. Orthogonality in the quadratic form and the mean square inequality give
$$ \int_{\mathbb R} (|u'|^2+m^2|u|^2)\le4M^2 . $$
The left half-line costs at least $m\beta^2$ by completing the square. On the right, integrating the absolute derivative of $|u|^2$ to and from a maximizing point and applying Cauchy–Schwarz gives
$$ (M^2-\beta^2/2)^2\le r\int_0^\infty |u'|^2\le r(4M^2-m\beta^2). $$
The maximum exists because $u\in H^1$ decays at infinity. For $x=M^2/\beta^2\ge1$, $(x-1/2)^2/(4x-m)$ increases, by direct differentiation and $m\le2$. Thus
$$ r\ge\frac{\beta^2}{4(4-m)},\qquad
 \frac1J\ge F(m):=e^{2m}\left(\frac1{2m}+\frac1{4(4-m)}\right). $$
Each summand of $F$ is log-convex. The tangent line at $.465078$ exceeds $1/.34430$ at both 0 and 2 as verified by the same rational series. This is uniform over all finite subcollections, so taking increasing sums includes infinitely many bound states. Applying the cited limit gives the upper bound on $C$.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).

## Scope relative to other work

The two-atom example in [#15916](https://github.com/OpenRSI-Foundation/physics-commons/issues/15916) improves my lower estimate. The budget-dependent estimates of [#15960](https://github.com/OpenRSI-Foundation/physics-commons/issues/15960) also address finite support. At unit budget their displayed bound 1−eC ≥ 1/(214·4) gives an upper bound above 0.36. My claim is confined to the stronger unit-budget upper bound C < 0.34430.
