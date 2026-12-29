# A uniform bound for the centered interaction of any state

Use [PRESSURE.md](PRESSURE.md), including its notation and the
[square-lattice density bounds](DENSITY.md). Define the excitation
density and kinetic excess relative to the zero-temperature free sea,

$$
 x_\sigma=\frac1V\sum_k x_{k\sigma},\quad
 e_\sigma=\frac1V\sum_k d(k)x_{k\sigma},\quad
 x=x_\uparrow+x_\downarrow,\qquad e=e_\uparrow+e_\downarrow.
$$

For **arbitrary states**, with an error tending to zero uniformly in the
state as $V\to\infty$,

$$
 |C_V|=\left|\frac1V\sum_i\langle
 (n_{i\uparrow}-q)(n_{i\downarrow}-q)\rangle\right|
 \le 4\sqrt e+o(1),\qquad q=7/16.
 \tag{1}
$$

This eliminates the logarithm one would get by optimizing the first
term of (3) in [PRESSURE.md](PRESSURE.md) at very small $U$. It implies
the following bounds for the **original** Hubbard model,

$$
 0\le p_{U,T}(\bar\mu)-p_{0,0}(\mu_f)-Uq^2
 \le 5U^2+\tfrac{20}3 T^2,\qquad \bar\mu=\mu_f+Uq,\quad U,T\ge0 .
 \tag{2}
$$

For $U,T\le10^{-3}$, every $\mu$ with $7/8\in\partial p_{U,T}(\mu)$
satisfies
$$
 |\mu-\bar\mu|\le \sqrt{26U^2+34T^2}.
 \tag{3}
$$
The explicit interval in [PRESSURE.md](PRESSURE.md) is stronger for
some larger couplings. No regularity assumption on the interacting
Fermi surface enters either argument.

## 1. Free shell volumes

Let $P$ be the particle modes $\epsilon(k)\ge\mu_f$ and $B$ the
remaining modes. Write $M_V(t)$ for the larger of the fractions of
all momenta that belong to $P$ or to $B$, respectively, and also
have $d(k)\le t$. Their sum is $L_V(t)$. Both functions converge
uniformly on $[0,\infty)$ to their continuous torus-measure counterparts
$M,L$. Indeed indicator Riemann sums converge at each threshold since
all level sets have zero area. For the uniform statement bracket each
threshold between consecutive points of a finite mesh on the bounded
energy range and use monotonicity and continuity of each limiting
distribution.

For all $t\ge0$,
$$
 M(t)\le 3t/8,\qquad L(t)\le 2t/3.
 \tag{4}
$$
For $t\le0.15$ use the one-spin density bound $\nu<0.28$ of
[PRESSURE.md](PRESSURE.md). For $0.15\le t\le5$ use
$\nu(E)\le (\log(16/|E|)+1/2)/(2\pi^2)$ within the band, extended
as an upper bound to $0<|E|\le6$ since the right side remains positive.
It is even and decreases in $|E|$. Its integral on any interval of
length $b$ under consideration is therefore at most its integral on
the centered interval, namely $b(\log(32/b)+3/2)/(2\pi^2)$.
Use $b=t,2t$ respectively. The constants follow from
$\log(32/0.15)<5.4$, $\log(16/0.15)<4.8$ and $\pi>3.14$.
For $t>5$ unit mass suffices.

The layer-cake formula yields
$$
 e_\sigma\ge\int_0^\infty (x_\sigma-L_V(t))_+\,dt
 \ge \tfrac34 x_\sigma^2-o(1),\qquad
 x\le\sqrt{8e/3}+o(1).
 \tag{5}
$$
In the second inequality one can replace $L_V(t)$ by
$2t/3+\|L_V-L\|_\infty$ and integrate the positive part.
All errors here and below are uniform.

## 2. A structure-factor bound for the other spin

Use $q_V=|B|/V$, $r_V=\min(q_V,1-q_V)$,
$p_V=\max(q_V,1-q_V)$. Work first with one spin, suppressing its
label. The annihilators for particles and holes are
$a_k=c_k$ on $P$ and $b_l=c_l^\dagger$ on $B$. Put
$$
 a_i=V^{-1/2}\sum_{k\in P}e^{\mathrm i k\cdot i}a_k,\qquad
 b_i=V^{-1/2}\sum_{l\in B}e^{-\mathrm i l\cdot i}b_l,\qquad
 c_i=a_i+b_i^\dagger .
$$
The subscripts $i$ denote lattice positions and the subscripts $k,l$
denote momenta. Define
$$
 D_i=n_i-q_V=A_i+C_i^\dagger+C_i,\qquad
 A_i=a_i^\dagger a_i-b_i^\dagger b_i,\qquad C_i=b_i a_i .
$$
In the next bounds $x_\tau$ refers to the spin in this decomposition.
The two positive operators $a_i^\dagger a_i,b_i^\dagger b_i$ commute
and are bounded by $1-q_V,q_V$, respectively. Thus
$$
 V^{-1}\sum_i\langle A_i^2\rangle\le p_V x_\tau,\qquad
 V^{-1}\sum_i\langle C_i^\dagger C_i\rangle
 \le q_V(1-q_V)x_\tau .
 \tag{6}
$$
Indeed the product of the two positive operators is bounded by
$q_V$ times the first and by $1-q_V$ times the second. Take a
convex combination with weights $1-q_V,q_V$.

For any of these operator fields use the Fourier convention
$Z_Q=V^{-1/2}\sum_i e^{-\mathrm i Q\cdot i}Z_i$.
In particular
$$
 C_Q=V^{-1/2}\sum_{\substack{l\in B\\l+Q\in P}} b_l a_{l+Q},\qquad
 [C_Q,C_Q^\dagger]=
 V^{-1}\sum_{\substack{l\in B\\l+Q\in P}}
 (1-b_l^\dagger b_l-a_{l+Q}^\dagger a_{l+Q})\le r_V I.
$$
Distinct pairs in this sum use disjoint modes, so their even
monomials commute. Since $D_Q=A_Q+C_Q+C_{-Q}^\dagger$, the triangle
inequality, Parseval and (6) give for **every** subset $S$ of momenta
$$
 \left(\frac1V\sum_{Q\in S}\langle D_Q^\dagger D_Q\rangle\right)^{1/2}
 \le\sqrt{r_V|S|/V}+\kappa_V\sqrt{x_\tau},\qquad
 \kappa_V=\sqrt{p_V}+2\sqrt{q_V(1-q_V)} .
 \tag{7}
$$
For the creation term use
$\langle C_{-Q}C_{-Q}^\dagger\rangle
\le r_V+\langle C_{-Q}^\dagger C_{-Q}\rangle$.
The norm used in (7) is the square root of the sum of the state
mean squares, which is a seminorm for a mixed state as well.

## 3. Ordering the two excitation energies

Restore the spin labels and use $D_i$ above for spin $\tau$.
For the opposite spin $\sigma$, bound
$Z=V^{-1}\sum_i\langle a_{i\sigma}^\dagger b_{i\sigma}^\dagger D_i\rangle$.
In its Fourier expansion assign the pair $k\in P,l\in B$ to the larger
of $d(k),d(l)$, breaking ties in favor of $k$. Then
$$
 Z=\frac1V\sum_{k\in P}\langle a_{k\sigma}^\dagger Y_k\rangle
   -\frac1V\sum_{l\in B}\langle b_{l\sigma}^\dagger Y_l\rangle ,
$$
where
$$
 Y_k=V^{-1/2}\sum_{\substack{l\in B\\d(l)\le d(k)}}
      b_{l\sigma}^\dagger D_{k-l},\qquad
 Y_l=V^{-1/2}\sum_{\substack{k\in P\\d(k)<d(l)}}
      a_{k\sigma}^\dagger D_{k-l}.
$$
The minus sign comes from reversing the particle and hole creation
operators. All $D_Q$ commute with each other, their adjoints and the
opposite-spin algebra. Thus for either type of index $j$,
$$
 \langle Y_j^\dagger Y_j\rangle
 \le \langle\{Y_j^\dagger,Y_j\}\rangle
 =V^{-1}\sum_{Q\in S_j}\langle D_Q^\dagger D_Q\rangle ,
$$
where $S_j$ is the set of transfers in that sum. There are no repeated
transfers at fixed $j$, and $|S_j|/V\le M_V(d(j))$.
Apply Cauchy-Schwarz to the expectation for each mode, then (7) and
(4), and finally Cauchy-Schwarz over modes. This gives
$$
 |Z|\le V^{-1}\sum_j\sqrt{x_{j\sigma}}
 \left(\sqrt{r_V M_V(d(j))}+\kappa_V\sqrt{x_\tau}\right)
 \le \sqrt{3r_V e_\sigma/8}
       +\kappa_V\sqrt{x_\sigma x_\tau}+o(1).
 \tag{8}
$$

The diagonal part $V^{-1}\sum_i\langle A_{i\sigma}D_i\rangle$
has absolute value at most $p_V x_\sigma$ since the factors commute
and $\|D_i\|\le p_V$. The other two terms give $2\operatorname{Re}Z$.
Replacing $q_V$ by $q$ in the original covariance costs $o(1)$.
Average the estimates for both choices of $\sigma$.
Since $r_V\to7/16$, $p_V\to9/16$, $\lim\kappa_V\le7/4$,
$$
 |C_V|\le \frac{65}{32}x+\frac{\sqrt{21}}{8}\sqrt e+o(1).
$$
The coefficient of $\sqrt e$ after (5) is at most
$(65/32)\sqrt{8/3}+\sqrt{21}/8<4$. This proves (1).

## 4. Pressure and supporting slopes

Use the same pressure comparison as in [PRESSURE.md, §2](PRESSURE.md).
The interaction error is at most $4U\sqrt e+o(1)$ at fixed $U$.
Absorb $4e/5$ of the kinetic energy to give
$4U\sqrt e-4e/5\le5U^2$. Use the remaining $e/5$ for the entropy
bound. For $T>0$ its contribution in the limit is at most
$$
 2T\int e^{-d(k)/(5T)}\frac{d^2k}{(2\pi)^2}
 = 2T\int_0^\infty L(t)\,e^{-t/(5T)}\frac{dt}{5T}
 \le\frac{20}{3}T^2 .
$$
This proves (2), including $T=0$ by simply omitting the entropy term.

Write $A=5/4+U/4$, $B=5U^2+(20/3)T^2$. For any supporting $\mu$
the convex function $p_{U,T}(v)-nv$ is minimized at $v=\mu$.
It cannot exceed its value at $\bar\mu$ anywhere on the segment
between $\mu$ and $\bar\mu$. Use the free trial states of
[PRESSURE.md, §3](PRESSURE.md) at $v=\mu$ with density
$n+\operatorname{sign}(\mu-\bar\mu)\Delta$ to conclude
$$
 |\mu-\bar\mu|\Delta-A\Delta^2\le B,\qquad 0<\Delta\le0.004 .
$$
For $U,T\le10^{-3}$ and $B>0$, $\sqrt{B/A}\le0.004$, so that
$|\mu-\bar\mu|\le2\sqrt{AB}$ by this choice of $\Delta$.
For $B=0$ take $\Delta$ to zero. Squaring gives (3).

The [additional scalar checks](check_fluctuation.py) use exact
rational comparisons, including the series bounds for the logarithms
in (4). Run `python -IBSO check_fluctuation.py` in this directory.
