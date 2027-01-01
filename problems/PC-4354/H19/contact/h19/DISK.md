# From a supporting field to a nonzero momentum disk

We prove the linear estimate in [the main note](README.md). Use the selected packet of (3) there with fixed total number, site means $n_i^*$, energy per site $e(\rho)+o(1)$, and grand parameter $\mu\le3.30452$. Write $C_{ij}$ for the expectation of the spin-summed bond hopping without the minus sign, so $|C_{ij}|\le2$. No pointwise sign assumption on these numbers is needed.

Take any sequence with $\limsup|q|\le Q\le0.038$. Use an auxiliary shift $z$ uniform in $[-\pi/J,\pi/J]$, where $J$ is the order of the nonzero torus momentum. Below $\theta$ at site $i$ means $q\cdot i-\alpha_0+z$ and $\langle\!\langle\cdot\rangle\!\rangle$ averages over sites and shifts. For functions only of $\theta$ this is the exact uniform circle mean, denoted also by $\int_{\mathbb T}$. With $r$ as in (3) of the main note,
$$
 \langle\!\langle(n_i^*-1)\cos\theta\rangle\!\rangle
 = r\,\mathrm{sinc}(\pi/J)\ge r(1-Q^2/24)-o(1).
\tag{1}
$$
Indeed $J\ge2\pi/|q|$. The shift leaves the packet fixed.

## 1. A weighted energy comparison

Suppose $e(n)\ge A+B'n$ for all $n$. Consider a function $F$ equal to the positive part of a shifted cosine or negative cosine, optionally capped at a positive constant. We use only cases where its minimum is zero. Put $h=|F'|$ almost everywhere. On each monotone half circle $h$ equals $|\sin\theta|$ on an interval and zero elsewhere. Let $\Omega=\max F$, and let $T$ bound the total variation of $h$ on the circle. The estimate we need is
$$
 \langle\!\langle F(\theta)
  [A+B'n_i^*-e(\rho)-\mu(n_i^*-\rho)]\rangle\!\rangle
 \le \mathcal C(\Omega,T;Q)+o(1),
$$
$$
 \mathcal C(\Omega,T;Q)=\frac{4\Omega Q}{\pi^2}
       +\frac{TQ^2}{2\pi}+\frac{4Q^3}{\pi}.
\tag{2}
$$

### Cutting at one level

Write $q=2\pi k/L$ with $k\in\mathbb Z^2\setminus\{0\}$ and $k=g\nu$ for $g=\gcd(|k_1|,|k_2|)>0$, $\nu$ primitive. Set $v=(-\nu_2,\nu_1)$, and for $x\in\mathbb Z^2$ use coordinates
$$
 m(x)=\nu\cdot x,\qquad u(x)=v\cdot x/|\nu|^2 .
$$
Each integer $m$ occurs and its lattice points have $u$ separated by one. The representatives $m_0\le m<m_0+L$, $0\le u<L$ form a full fundamental set for the torus even for real $m_0$. There are $L^2$ points, and two equivalent ones would first have equal $m$ and then have $u$ differing by a multiple of $L$.

Fix $z$ and a level $0<\lambda<\Omega$. Split the real $m$ line at all crossings of $F(2\pi g m/L-\alpha_0+z)=\lambda$. Choose $m_0$ at a crossing. Crossing positions repeat after $L$ in $m$. The integer layers in every component of the split interval, with $0\le u<L$, form a finite shape tiling the infinite lattice by translations if nonempty. Indeed for $p$ successive layers choose $a\in\mathbb Z^2$ with $\nu\cdot a=p$. Translates by integer multiples of $a$ occupy disjoint consecutive layer ranges. Within each range translates by multiples of $Lv$ cover every layer once, independently of the offset of its $u$ interval. Empty components may be skipped. We retain the cuts even when a real interval between crossings contains no layer.

Use the open Hamiltonian of each such shape on its restricted packet state. By the tiling property proved in Section 1 of the main note its energy is bounded below by its size times $e$ at its own mean density. Apply $A+B'n$ on components with $F>\lambda$ and $e(\rho)+\mu(n-\rho)$ on the others. Relative to the original energy each missing hopping bond adds $C_{ij}$. For the forward bond in direction $j$ its lifted segment crosses a cut exactly when its endpoints cannot stay in the same real $m$ interval. If there is a crossing the bond is missing, even if it passes two cuts. A wrapped endpoint cannot give a different retained nearest-neighbor lift of that same bond when $L>2$. Additional missing bonds at $u=0,L$ cost $O(1/L)$ per site uniformly in the level, since a step changes $u$ by at most one and each of the $L$ layers has at most one exiting point in each forward direction. Endpoint coincidences are immaterial for integration in $\lambda$.

Subtract the supporting energy of the full state, divide by $V$ and integrate $\lambda$ from zero to $\Omega$. The unsmoothed boundary cost, before averaging in $z$, is
$$
 V^{-1}\sum_{i,j} C_{i,i+\hat e_j}\, w_j(\theta_i)+o(1),\qquad
 w_j(\theta)=\max_{[\,\theta,\theta+q_j\,]}F-
             \min_{[\,\theta,\theta+q_j\,]}F .
\tag{3}
$$
Here the interval is the straight segment in either orientation with the periodic function lifted to the real line. The range counts each crossed level once. Counting both passages of the same level with a signed hopping coefficient could invalidate this bound.

### Estimating the signed weighted hopping

Set $\delta=q_j$, $H_\delta(\theta)=\int_0^1 h(\theta+s\delta)\,ds$ and $P_\delta=\sqrt{h(\theta)h(\theta+\delta)}$. The term vanishes if $\delta=0$. Otherwise on a segment avoiding the zeros of sine, $w_j=|\delta|H_\delta$. Moreover $H_\delta\ge P_\delta$ there. If both endpoint values of $h$ are positive, the entire segment lies on one active interval and $|\sin|$ is concave on it. Otherwise $P_\delta=0$. Thus
$$
 |w_j/|\delta|-P_\delta|\le H_\delta-\min(h(\theta),h(\theta+\delta))
$$
away from those exceptional segments. The exceptional starting points have circle measure at most $|\delta|/\pi$. On them $h$ along the segment is at most $|\delta|$, so adding $2|\delta|$ to the right is sufficient. The circle mean of $H_\delta$ equals that of $h$. Subtracting the mean of the minimum gives half the mean absolute translate difference, at most $T|\delta|/(4\pi)$ by bounded variation. It follows that replacing $w_j$ by $|\delta|P_\delta$ in (3) after the shift average costs at most
$$
 T\delta^2/(2\pi)+4|\delta|^3/\pi ,
$$
using $|C_{ij}|\le2$. Summing both directions gives the last two terms of (2).

For the remaining term use $\Lambda_{ii}=\sqrt{h(\theta_i)}$, the nearest-neighbor adjacency $A_j$ along direction $j$ and $B_q=\sum_j |q_j| A_j$. With the one-particle matrices $0\preceq G_\sigma\preceq I$ of the packet the weighted sum equals
$$
 V^{-1}\sum_\sigma \mathrm{tr}(G_\sigma\Lambda B_q\Lambda)
 \le 2V^{-1}\mathrm{tr}(\Lambda (B_q)_+\Lambda).
$$
The positive part has constant diagonal. Since $\mathrm{tr}\,B_q=0$, twice this diagonal is $V^{-1}\mathrm{tr}|B_q|$. Its Riemann sum differs by $o(1)$ uniformly in the bounded coefficients from the normalized integral of
$2||q_1|\cos x+|q_2|\cos y|$. Average first over a simultaneous uniform shift of $x,y$, then use Cauchy–Schwarz on $||q_1|e^{ix}+|q_2|e^{iy}|$. This gives at most $4|q|/\pi$. Finally $\int_{\mathbb T}h=\Omega/\pi$. This proves (2).

## 2. A complementary pseudospin estimate

Put $\Delta=4-\mu$. For a bounded real profile $f_i$, the staggered onsite pair rotation from [Section 3 of the earlier proof](https://github.com/fykuang02/open-problem/blob/07f068d1d4e27dc7c8ec2574c78d8737275e2dca/problems/PC-4354/H19/README.md#3-pseudospin-rotation-and-the-weighted-kinetic-cost) gives
$$
 \Delta V^{-1}\sum_i(n_i^*-1) f_i^2
 \le (4V)^{-1}\sum_{\langle i,j\rangle} C_{ij}(f_i-f_j)^2+o(1).
\tag{4}
$$
For completeness use the exponential of $\frac u2\sum_i f_i(\eta_i^+-\eta_i^-)$ with $\eta_i^+=(-1)^{i_1+i_2}c^\dagger_{i\uparrow}c^\dagger_{i\downarrow}$. The adjoint action sends the up annihilator to $\cos(uf_i/2)c_{i\uparrow}+(-1)^{i_1+i_2}\sin(uf_i/2)c^\dagger_{i\downarrow}$ and the down annihilator to the analogous expression with opposite sign and exchanged spins. Charge-changing expectations vanish. On edges with opposite staggering the hopping mean is multiplied by $\cos(u(f_i-f_j)/2)$. Even for odd $L$ only $O(L)$ wrap bonds may fail this identity. The onsite grand term $4(n_i-1)^2+\Delta(n_i-1)-\mu$ changes only by multiplying the mean of $n_i-1$ by $\cos(uf_i)$. Uniform convergence of mean-density minima gives a lower bound $e(\rho)-\mu\rho-o(1)$ on every rotated grand energy per site. Divide its change by $u^2/2$, take the volume limit and then $u\to0$. The Taylor error after division is uniformly $O(u^2)$ for bounded profiles. This proves (4), uniformly also in the auxiliary shift.

For $\eta\in[0,1)$ set $x=\cos\theta+\eta$. To estimate $x_+$ use $f_i=F_s(x)$ where
$$
 F_s(x)=
 \begin{cases}
 0 & x\le-s,\\
 (x+s)/(2\sqrt s)&-s\le x\le s,\\
 \sqrt x & x\ge s .
 \end{cases}
$$
For $Q>0$ take $s=Q/2$. The choices below have $(\eta+s)^2\le3/4$. On the transition interval $0\le F_s^2-x_+=(s-|x|)^2/(4s)$ and the circle-induced density of $x$ is at most $2/\pi$. Therefore the mean error is at most $s^2/(3\pi)$. The normalized integral of the squared angular derivative of $F_s(\cos\theta+\eta)$ is at most
$$
 \frac{2+\log(2/s)}{4\pi}.
$$
Indeed change variables to $x$ on each half circle, bound the remaining $|\sin\theta|$ by one, and integrate $1/(4s)$ on $[-s,s]$ and $1/(4x)$ on $[s,2]$. Cauchy–Schwarz along a segment bounds the mean squared translate difference by the shift squared times this derivative integral. Applying (4) with $C_{ij}\le2$ and $|n_i^*-1|\le1$ gives for any $0<\Delta_0\le\Delta$
$$
 \langle\!\langle(n_i^*-1)(\cos\theta+\eta)_+\rangle\!\rangle
 \le \mathcal E(Q,\Delta_0)+o(1),\qquad
 \mathcal E=\frac{Q^2}{12\pi}+\frac{11Q^2+Q/5000}{8\pi\Delta_0}.
\tag{5}
$$
Here $Q\log(4e^{-9}/Q)\le4e^{-10}<1/5000$. For $Q=0$ take fixed small $s>0$ through the volume limit and then send it to zero. All $o(1)$ inequalities may equivalently be read as limsup bounds.

## 3. Combining the three tests

The letters $a,b$ in this section denote angular fractions. Write $a_{\rm ch}=2\limsup\sqrt{W_L(q)}$ for the charge amplitude. For $0<a\le b\le 1/2$ put
$$
 \tau=\cos(\pi a),\quad \eta=\cos(\pi b),\quad
 f=(-\cos\theta-\tau)_+,\quad
 g=(\cos\theta+\tau)_+-(\cos\theta+\eta)_+ .
$$
The latter function is a positive part capped at $\tau-\eta$. Define
$$
 J(v)=\frac{\sin(\pi v)}{\pi}-v\cos(\pi v),\qquad
 F=\int_{\mathbb T}f=J(a),\quad G=\int_{\mathbb T}g=\tau+J(a)-\eta-J(b).
$$
The variations of the absolute derivatives are at most $4\sin(\pi a)$ for $f$ and four for $g$. In fact each active half of $f$ rises from the zero of sine to $\sin(\pi a)$ and drops back to zero, up to orientation. For $g$ use that $|\sin|$ on each half circle is unimodal with maximum one. Set $C_f=\mathcal C(1-\tau,4\sin(\pi a);Q)$, $C_g=\mathcal C(\tau-\eta,4;Q)$.

Use the constants $\alpha,\beta,B,\mu_0,U_*,C,D,d$ of the main note. From (2) with the six-field line, for $\mu>\beta$,
$$
 \langle\!\langle f(1-n_i^*)\rangle\!\rangle
 \le L_f+o(1),\qquad L_f=dF+\frac{CF+C_f}{\mu-\beta}.
$$
One may always use $L_f=F$ by nonnegativity of the density. For $a<b$ and $\mu<\mu_0$, the H13 line gives
$$
 \langle\!\langle g(n_i^*-1)\rangle\!\rangle
 \le H_g+o(1),\qquad H_g=\frac{DG+C_g}{\mu_0-\mu}-dG .
$$
Both comparisons use $e(\rho)\le U_*$ with a nonnegative test weight. If $a=b$, set $H_g=0$ for all $\mu$.

Now $\cos\theta=-\tau-f+g+(\cos\theta+\eta)_+$. The packet mean density tends to $\rho$, so (1), (5) and the two estimates give
$$
 (1-Q^2/24)a_{\rm ch}\le
 2(d\tau+L_f+H_g+\mathcal E(Q,\Delta_0)).
\tag{6}
$$

## 4. Rational comparison on the entire disk

Let $M=\mu_0-D/d$ and $m(Q)=M-5.33Q$. The script [disk.py](disk.py) checks $0.6<m(Q)<1.16$ throughout. Use the following choices.

| Chemical potential | $a$ | $b$ | $L_f$ | $\Delta_0$ |
|---|---:|---:|---|---:|
| $\mu\le0.6$ | 0.18 | 0.50 | $F$ | 2.84 |
| $0.6\le\mu\le m(Q)$ | $a_Q$ | 0.39 | six-field | 2.84 |
| $m(Q)\le\mu\le3.31$ | $a_Q$ | $a_Q$ | six-field | $4-\mu$ |

| $Q$ interval | $a_Q$ |
|---|---:|
| $[0,0.010]$ | 0.254 |
| $[0.010,0.024]$ | 0.240 |
| $[0.024,0.034]$ | 0.220 |
| $[0.034,0.038]$ | 0.210 |

For fixed $Q$ the first row increases in $\mu$ and each of the other two rows is convex in $\mu$ as a sum of reciprocals of positive affine functions with positive multipliers and constants. Thus only five endpoint values are needed. In the last row keep $\Delta_0=4-\mu$ until this convexity step. Its reciprocal is convex there. Only after choosing the endpoints, replace $\Delta_0$ by the lower bounds $2.84$ at $\mu=m(Q)$ and $0.69$ at $\mu=3.31$ in the increasing reciprocal cost.

At each endpoint a rational upper estimate of the right side of (6) is convex in $Q$ on the indicated radius interval. The constant-field terms are polynomials with nonnegative nonconstant coefficients. For the six-field term at $\mu=m(Q)$ the numerator has only nonnegative coefficients and the positive denominator decreases affinely. For the H13 fraction at this moving endpoint let its rational upper numerator be $c_0+c_1 Q+c_2Q^2+c_3Q^3$ and its denominator $D_0+S Q$, $D_0=\mu_0-M$, $S=5.33$. Twice differentiating the terms through degree two gives
$$
 \frac{2(c_0 S^2-c_1 D_0 S+c_2 D_0^2)}{(D_0+S Q)^3}.
$$
The checker verifies nonnegativity. The cubic term divided by the same denominator is convex for $Q\ge0$ by differentiation.

The comparison polynomial $(0.22428+0.265Q)(1-Q^2/24)$ is concave. Strict comparison at both endpoints of each radius interval suffices. The checker uses Machin bounds for $\pi$ and Taylor polynomials through degree 30 with error at most $2^{31}/31!+10^{-25}$ for the sines and cosines. It uses upper bounds on $F$ and on the numerator occurrence of $G$, a lower bound on $G$ in $-dG$, and outward bounds on every coefficient of the costs. All 40 strict comparisons are made with rational arithmetic. This establishes the claimed estimate uniformly on the disk.
