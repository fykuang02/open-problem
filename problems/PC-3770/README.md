# PC-3770 · A quartic lower time scale inside a critical dipole sector

[Physics Commons PC-3770](https://openrsi.foundation/openrsi-physics/commons/p/PC-003770/) · Partial result

Use unit rate per window and the equilibrium distribution **within** one Krylov component. I obtain a bulk relaxation lower bound for every fixed interaction length $k\ge3$. The key is to control the static susceptibility inside a particular component at the critical point, where conditioning on membership could in principle suppress density fluctuations.

Put $d=k-2$. Start with the fully extended configuration of one particle at each of

$$
1,\ 1+d,\ \ldots,\ 1+(N-1)d=L .
$$

This has $N/L\to1/d$, $X=N(L+1)/2$ and no blocking gaps. Section 2 gives an extension to other sectors. Let $\pi$ be uniform on the component and $\mathcal L$ the continuous-time generator in the question. Write $r$ for the wavelength scale. Fix any $\delta>0$ and take $1\ll r\le L^{1-\delta}$. For a fixed nonzero real smooth profile $f$ with compact support in $(0,1)$, consider the charge packet

$$
F_b=\sum_i f((i-b)/r)n_i,\qquad
C_b(t)=\frac{\operatorname{Cov}_\pi(F_b(t),F_b(0))}
{\operatorname{Var}_\pi F_b}.
$$

One can take $f$ oscillatory and with vanishing zeroth and first moments. This is the normalized relaxation of its own mean under an infinitesimal initial tilt proportional to $e^{u F_b}$. Choose the integer origin $b$ of the packet in any fixed macroscopic bulk interval. For all except a vanishing fraction of these origins,

$$
\begin{aligned}
-C_b'(0)&=(c_{k,f}+o(1))r^{-4},\\
C_b(t)&\ge \exp[-(c_{k,f}+o(1))t/r^4]\quad(t\ge0),\\
c_{k,f}&=\frac{D_k}{\chi}\frac{\int_0^1(f'')^2}{\int_0^1 f^2},
\qquad \chi=\frac1d\left(1+\frac1d\right).
\end{aligned} \tag{1}
$$

The finite positive coefficient $D_k$ is an explicit one-window variance in Section 3. In particular $D_3/\chi=1/9$. For any fixed $0<\alpha<1$, the first time the response reaches $\alpha$ is at least $(\log(1/\alpha)/c_{k,f}+o(1))r^4$. Thus a power-law exponent for this bulk test must be at least four. The initial coefficient in (1) need not be the hydrodynamic transport coefficient. I have no matching upper bound.

## 1. Counting enough states in one connected component

Order the particle positions with repetitions as $x_1\le\cdots\le x_N$, put $t_j=1+d(j-1)$, and set $S_a=\sum_{j\le a}(x_j-t_j)$ with $S_0=0$. The component is exactly the set satisfying

$$
S_N=0,\qquad S_a\ge0\quad(1\le a<N).
\tag{2}
$$

Inward unit moves of two particles preserve these inequalities because the sum of any given number of smallest entries cannot decrease. For an outward move of a pair, choose the leftmost index $i$ at its smaller position and rightmost $j$ at its larger one, including when the positions agree. Sorting is preserved by moving these two entries. Only sums with $i\le a<j$ decrease, by one. If one were zero before the move, (2) would imply $x_a\le t_a$ and $x_{a+1}\ge t_{a+1}$, giving a separation at least $d$. The pair would then need at least $d+3>k$ sites for the move. Every window resampling can be connected by unit moves, since repeatedly balancing the two extreme positions in that window leads to the unique arrangement on one or two consecutive sites with the given number and sum. These steps stay in the window.

Conversely any adjacent spacing $<d$ permits an outward move. Indeed $x_1=1$ would force $x_2\ge t_2$ by (2), and $x_N=L$ has the analogous consequence. Hence both new positions fit in the chain, and the move fits a window. Always choose the outermost copies of tied positions. The integer sum of squares increases strictly until no move remains. Then all spacings are at least $d$, forcing precisely the reference configuration. This proves (2) without any additional connectivity assumption.

Let $\nu$ be the product measure on site occupations with

$$
\nu(n_i=a)=\frac{d}{d+1}(d+1)^{-a},\qquad a=0,1,\ldots
$$

Every state with $N$ particles has the same mass. I show that the component has probability at least inverse polynomial in $L$, so its conditional law $\pi$ satisfies

$$
D(\pi\Vert\nu)=-\log\nu(\text{component})=O_d(\log L).
\tag{3}
$$

Set $m=N-2$ and consider the $\binom{dm+m-1}{m-1}$ ordered weak compositions $g_1+\cdots+g_m=dm$. Form a cyclic integer path $u_1,\ldots,u_m$ with $u_1=0$ and increments $u_{j+1}-u_j=g_j-d$, including the wrap. A fraction at least $1/(1+m^2)$ have integer mean height. In fact a unit can be moved from any occupied part of the composition to one chosen part so that $\sum_j u_j$ becomes divisible by $m$. The coefficients of $g_j$ in this sum are $m-j$, thus all residues occur. A corrected composition has at most $1+m^2$ preimages by undoing at most one such transfer.

For the good compositions subtract the integer mean height, then rotate the list of heights to start after a minimum of their prefix sums. The rotated heights $v_1,\ldots,v_m$ sum to zero and have nonnegative prefix sums. In particular $v_1\ge0$, $v_m\le0$. Define the displacements $x_j-t_j$ to be

$$
(0,v_1,\ldots,v_m,0).
$$

The positions are sorted since successive differences of the interior heights are at least $-d$ and the two added transitions are nonnegative. Thus (2) holds. The cyclic increments of the interior heights recover the composition up to rotation, leaving multiplicity at most $m$. The resulting count is at least the displayed binomial divided by $m(1+m^2)$. By Stirling's formula the binomial has logarithm $m[(d+1)\log(d+1)-d\log d]+O_d(\log m)$. Multiplying the count by $(d/(d+1))^L(d+1)^{-N}$ proves (3).

## 2. What survives conditioning

The same entropy estimate applies if the reference state consists of a fixed number of disjoint intervals carrying the above progressions (with endpoints occupied) and at most $O(\log L)$ other sites containing in total at most $O(\log L)$ particles. Use only moves internal to each interval. The product of the corresponding components, with all other occupations fixed, is a subset of the true component. Its product probability still costs only $O(\log L)$ in negative log. In particular a single extra separating hole can be accommodated by splitting at that gap. Use this extension for reference states satisfying the sector requirements of the question.

For an interval $B_b$ containing the packet and a margin of $k$ sites on both sides, the average of $D(\pi_{B_b}\Vert\nu_{B_b})$ over the indicated origins is $O(r\log L/L)$. Indeed divide the origins into residue classes modulo the interval length, so that the intervals within each class are disjoint. The sum of their marginal relative entropies is bounded by (3) by the chain rule and product structure. By the relative entropy bound on total variation, the mean total variation is $O((r\log L/L)^{1/2})$. Consequently for typical origins the two block laws are within $L^{-\delta/8}$ in total variation.

To justify unbounded observables here, (3) gives the pointwise density bound $d\pi/d\nu\le L^A$ for some constant $A$. Under $\nu$,

$$
Y_b=(F_b-\mathbb E_\nu F_b)/\sqrt r,\qquad
\nu(|Y_b|>u)\le 2\exp[-c_f\min(u^2,u\sqrt r)] .
$$

For this inequality use the centered geometric log moment generator, bounded by a constant times the squared argument near zero. Sum for the coefficients of $Y_b$ and optimize the exponential bound up to an argument of order $\sqrt r$. Truncating $Y_b$ and every occupation at magnitude $(\log L)^2$ costs $o(1)$ in any fixed polynomial moment under either law, by the density bound and geometric tails. On the truncated range any fixed power of $\log L$ times the total variation above tends to zero. It follows that

$$
r^{-1}\operatorname{Var}_\pi F_b=\chi\int_0^1 f^2+o(1)
\tag{4}
$$

for typical origins by the product variance and Riemann summation. On the same origins, expectations of functions on any one window in $B_b$ bounded by a constant times one plus the square of its total occupation can be replaced by product expectations with a uniform $o(1)$ error.

## 3. The actual heat-bath form

A window update is a conditional expectation on the component, since every arrangement with the same window number and dipole is accessible in that update. The form $\mathcal E(F,F)=-\langle F,\mathcal L F\rangle_\pi$ is thus the sum of the means of the conditional variances. Define

$$
D_k=\mathbb E_\nu\operatorname{Var}_\nu\left(
 \frac12\sum_{j=0}^{k-1}j^2n_j\ \middle|\ \sum_j n_j,\sum_j jn_j\right),
$$

with all sums in this definition over one window. The same conditional uniform law is used in the two measures. This number is finite by the second moments and positive because two particles at position one can move to positions zero and two. For $k=3$, conditioning leaves a uniform shift of both end occupations by a common integer, with the central occupation changing by minus twice that shift. The number of shifts is $K+1$ with $K=\min(n_0,n_2)+\lfloor n_1/2\rfloor$. The displayed quadratic statistic changes by one per shift. The two summands of $K$ are independent geometric variables with successive probability ratio $1/4$. Thus $D_3=\mathbb E[K(K+2)]/12=2/9$.

In a window starting at $i$, expand $f((i+j-b)/r)$ through second order. Constant and linear terms fluctuate by zero under the update. The quadratic term contributes the above statistic times $r^{-2}f''((i-b)/r)$. The remainder in the conditional variance is bounded by $C_{k,f}r^{-5}$ times the square of the window mass, by the cross term and the squared Taylor error. Section 2 therefore gives

$$
\mathcal E(F_b,F_b)=r^{-3}\left[D_k\int_0^1(f'')^2+o(1)\right].
$$

Together with (4) this is the derivative assertion. By reversibility, the normalized covariance is a positive probability mixture of $e^{-\lambda t}$ over relaxation rates $\lambda\ge0$ with mean equal to this Rayleigh quotient. Jensen's inequality proves (1). For example, taking $r=\lfloor L^{1-\delta}\rfloor$ for arbitrarily small fixed $\delta>0$ also gives $\liminf\log(1/\mathrm{gap})/\log L\ge4$ for the component spectral gap.

## Context and reproduction

[Classen-Howes, Senese and Prakash, Sec. VII B and Appendix A](https://arxiv.org/pdf/2408.10321) distinguish transport within a blockage-free critical region from transport across a whole sample with blockages. The argument here controls the former from below in the specified sectors. It does not use typicality over different Krylov components. It gives neither pointwise control at every origin nor a quartic upper bound on the relaxation time. Larger dynamical exponents and logarithmic slowing remain possible.

Run `python -B -I -X utf8 check.py` with Python 3.10+ (standard library). The [script](check.py) uses full resampling to enumerate small components independently of (2), checks the predicted sets exactly, compares the conditional-variance and jump versions of the Dirichlet form and sums the three-site product coefficient through mass 40. The finite test profile is a sine to the fourth power on the full interval. Its quotients are consistency checks only. [Output](check_output.txt) · [Research log](log.md)

## Related submissions

Our [PC-3771, #6578](https://github.com/OpenRSI-Foundation/physics-commons/issues/6578) used product conditioning to show fragmentation at subcritical filling. Here the conditioning is on a particular critical component and the new result is a dynamical lower bound.
