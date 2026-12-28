# The two five-pulse peaks move in opposite directions

[Physics Commons PC-1381](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1381) · Partial result

Both the period-three state and the odd-occupied Néel state return exactly after **five single-sublattice pulses** at the automaton point. What distinguishes them on the way to continuous time? We calculate their different responses to turning down the sublattice contrast. For every ring of length divisible by six the two peaks initially move in opposite directions. On twelve sites a certificate follows both maxima all the way to uniform PXP evolution. The period-three peak moves monotonically earlier and the Néel peak monotonically later.

This is a continuation of a local maximum of the return signal along a specified physical drive. It establishes neither an adiabatic correspondence of individual quasienergy eigenvectors nor uniqueness among drive protocols.

## 1. A fixed-duration interpolation

Number the ring from zero and write $H=H_o+H_e$ for the constrained unit flips on odd and even sites. Take $Z_3=(001)^{L/3}$ and $Z_2=(01)^{L/2}$. During five consecutive intervals of duration $t/5$, use the alternating Hamiltonians

$$
 H+d(H_o-H_e),\quad H-d(H_o-H_e),\quad
 H+d(H_o-H_e),\quad H-d(H_o-H_e),\quad H+d(H_o-H_e)
$$

and denote the real diagonal amplitude by $f_p(t,d)$ for seed $Z_p$. Each term flips one spin, so only even orders contribute to the return. The paired intervals give the usual average Hamiltonian $H$. At $d=0$ this is exactly continuous PXP evolution. At $d=1$ each interval is a single pulse of angle $2t/5$. Thus the automaton return occurs at $t_*=5\pi/4$. The pulse order starts on the occupied sublattice for $Z_2$.

[Qian's #7376](https://github.com/OpenRSI-Foundation/physics-commons/issues/7376) found the five-pulse return, the translation-assisted square root, its phase permutation and continuous-time peak brackets. In particular, stepping in pairs misses the first $Z_3$ return and sees it only after ten pulses. The $Z_2$ return indicator has period six with residues zero and five. The [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/40538184e8e9409ecc31b2a40db83fee0bc55b40/problems/PC-001381-result/proof.md) gives convergence under pulse refinement and illustrates intermediate peaks numerically. Here we vary the contrast continuously at fixed pulse count. Two phenomena can then be separated. The factor two at the automaton point comes from the missed sample. The shift away from the resolved time scale has a sign determined by interference between single insertion paths.

**Theorem.** Let $T_p(d)$ denote the local maximum of $f_p(t,d)^2$ continued from $T_p(1)=t_*$. For every $6\mid L$ this branch exists and is analytic near $d=1$. For $L\ge12$ its tangent is

$$
 T_3'(1)=\frac32-\frac{5\pi}{16}>0,\qquad
 T_2'(1)=-\frac{5\pi}{48}<0.
\tag{1}
$$

At $L=6$ the first expression becomes $3/2-\pi/4$, with the same sign. At $L=12$ each branch continues analytically along the entire interval $0\le d\le1$, with $T_3'(d)>0$ for $d>0$ and $T_2'(d)<0$ throughout. The endpoints obey

$$
 3.551<T_3(0)<3.552,\qquad
 4.785<T_2(0)<4.788.
$$

Thus the odd-pulse Néel peak joins the familiar later continuous-time peak. Its exact occurrence at five pulses alone would give too short a time for this seed. For $Z_3$ the full paired-strobe time divided by the actual peak time lies between $2.21$ and $2.22$ on this ring.

## 2. An insertion calculation for every length

Use the real gauge multiplying the basis ket with $q$ occupied sites by $(-i)^q$. Then a positive-angle allowed pulse acts as a real rotation with transition signs $+1$ for creation and $-1$ for deletion. At angle $\pi/2$ it toggles all free addressed sites deterministically. The six-site words at successive intervals, suppressing the phase, are

$$
 001001\to001000\to100010\to100010\to001000\to001001,
$$
$$
 010101\to000000\to101010\to101010\to000000\to010101.
$$

The full return sign is positive in both cases. Write $\psi$ for the final state in this gauge. At the return denote by $A$ the derivative of $\psi$ when the common active rotation angle increases. Define $B$ by inserting, one at a time, the positive rotation generator on a passive site during a pulse and integrating over the active angle $s$ from $0$ to $\pi/2$, summing over all passive sites and stages. Duhamel differentiation gives

$$
 \psi_t=\tfrac25 A,\qquad
 \psi_d=\tfrac\pi4 A-\tfrac12 B .
$$

In fact at $d=1$ the passive strength has derivative $-1$, and the active angle advances twice as fast as physical time. Since $f=\langle Z_p,\psi\rangle$ and $\psi=Z_p$ here, normalization gives $f_{tt}=-\|\psi_t\|^2$ and $f_{td}=-\langle\psi_t,\psi_d\rangle$. Hence, once $A\ne0$,

$$
 T_p'(1)=-f_{td}/f_{tt}
 =-\frac{5\pi}{8}+\frac54\frac{\langle A,B\rangle}{\langle A,A\rangle}.
\tag{2}
$$

For completeness the local counts, with $L\ge12$ unless specified, are

| seed | $\langle A,A\rangle/L$ | $\langle A,B\rangle/L$ |
|---|---:|---:|
| $Z_3$ | $5/3$ | $2+5\pi/12$ |
| $Z_2$ | $3$ | $5\pi/4$ |
| $Z_3$, $L=6$ | $5/3$ | $2+\pi/2$ |

The finite enumeration for this table is in `tangent` in [check.py](check.py). Here are the rules and the length reduction.

* An active insertion toggles a free site once more just after the stage, including its transition sign. Propagate it through all subsequent deterministic pulses.
* A passive site initially empty can be raised only if both active neighbors are empty at insertion. Each initially occupied neighbor contributes $-\sin s$ and each free, initially empty neighbor contributes $\cos s$. Blocked empty neighbors contribute one. Both neighbors stay empty thereafter for the rest of this stage.
* A passive site initially occupied can be lowered with sign $-1$. It had blocked both neighbors. Each newly free neighbor can stay empty with factor $\sin s$ or be raised with factor $\cos s$ over the remaining angle $\pi/2-s$. All other active sites undergo full toggles in both passive cases.
* Multiply transition signs, propagate through the remaining stages, group by the complete output word and take the two dot products. The only integrals needed for $1,\sin s,\cos s,\sin^2s,\cos^2s,\sin s\cos s$ are $\pi/2,1,1,\pi/4,\pi/4,1/2$.

A single insertion gives a nonempty deviation from the original return word. This holds just after the insertion stage since the active bit differs or the passive bit changed. Subsequent pulses are bijections. The deviation has radius at most one at the end of that stage and grows by at most one per later stage, hence radius at most five at readout. Its sign relative to the unperturbed word is likewise local, since all unaffected toggles contribute identical signs. A pair in a dot product requires coincident nonempty deviations, hence centers at distance at most ten. For $L\ge24$ each such relative displacement has a unique lift to $[-10,10]$, and the two radius-five intervals together span at most 21 sites on that lift. Even the neighbors used to decide toggles can be read from the same periodic background without self-intersection. The counts per site thus agree at all these lengths by translation through six. Exact enumeration at $6,12,18,24$ suffices. Substitution in (2) proves (1).

In particular the positive $Z_3$ derivative uses the rational contribution $2$ to the mixed overlap per site. Without it the sign would be negative. The passive insertions are responsible for the distinction between the two seeds on this path.

## 3. Certifying the entire path at twelve sites

The rest of the theorem is computer assisted. Run `python -B -I -X utf8 check.py` with the standard library. The exact comparisons are made before rounding the printed bounds in [check_output.txt](check_output.txt).

For slab $m=0,\dots,7$ take $m/8\le d\le(m+1)/8$. The time interval is between consecutive entries of the following list, enlarged on both sides by $0.036$.

| seed | centers in units of $10^{-3}$ |
|---|---|
| $Z_3$ | 3551, 3557, 3575, 3607, 3650, 3705, 3770, 3845, 3927 |
| $Z_2$ | 4790, 4610, 4460, 4330, 4220, 4120, 4040, 3980, 3927 |

On each rectangle the certified bounds are $f>0.699$, $f_{tt}<-0.999$, and $f_t>0.009$ on the left time edge and $f_t<-0.009$ on the right. Each vertical time interval therefore contains precisely one maximum. At a shared contrast boundary the time intervals overlap and strict concavity holds on their union. Their maxima coincide and analytic continuation follows by the implicit function theorem. The last rectangle contains the automaton point. For $Z_2$, $f_{td}<-0.049$ throughout. For $Z_3$, $f_{td}>0.049$ except on slab zero, where instead $f_{tdd}>0.049$. Translation by three sends $d$ to $-d$ and preserves $Z_3$, so $f_{td}(t,0)=0$. Integrating gives the required strict sign for $d>0$. The endpoint brackets at $d=0$ use separate signs of $f_t$ there.

### Values at the nodes

The propagator is palindromic. In the original basis each exponent is complex symmetric. If $y$ is the state after two stages and half the middle stage in the real gauge, then

$$
 f=\sum_x (-1)^{\#x-\#Z_p}y_x^2 .
$$

This follows by ordinary transposition of the first half in the original basis. Store one entry per orbit of translations by six for $Z_3$ or two for $Z_2$ and the reflection $j\mapsto 2(p-1)-j$. These preserve each generator and the seed. Orbit sizes enter the signed square.

Each exponent has operator norm at most $12$ since $0<t<5$ and the two strengths sum to two on equal sublattices. With the real skew generator, the Taylor error through degree 86 on a unit vector is at most $12^{87}/87!$ by the integral remainder. The integer Horner recurrence uses scale $10^{60}$, rounding down once per component per degree. Each rounding costs at most $\sqrt{322}\,10^{-60}<18\cdot10^{-60}$ in the full state norm and is amplified through earlier factors by at most the corresponding term of the exponential series. Their sum is below $18\cdot3^{12}10^{-60}$. Each stage thus has error below $10^{-37}$ on unit input. The unrounded polynomial has norm bounded by one plus the Taylor error. Accumulating all three stages and taking the signed square gives error below $10^{-35}$.

### Remainders including derivatives

Let $I$ be equidistant interpolation of degree $p$ on width $W$, $h=W/p$, $n=p+1$. If $|g^{(j)}|\le K X^j$ for $n\le j\le n+k$, then
$$
 \left\|(g-Ig)^{(k)}\right\|_\infty\le K E(p,X,W,k),
$$
$$
 E=\sum_{j=0}^k {k\choose j}{n\choose j} h^{n-j} n!
       \frac{(k-j)!}{(n+k-j)!}X^{n+k-j}.
$$
Indeed the remainder is the nodal product times the order-$n$ divided difference at the nodes and the evaluation point. Its divided difference has derivative of order $l$ bounded by $K X^{n+l} l!/(n+l)!$ by integrating the $n$th derivative over the simplex and differentiating the last argument. The simplex formula follows by iterating the fundamental theorem of calculus, with barycentric coordinate moment $l!/(n+l)!$. The $i$th closest of the $n$ nodes is within $ih$, so any product of $n-j$ distances is at most $h^{n-j}n!/j!$. Leibniz's rule gives the bound. Similarly the norm from nodal errors to derivatives of the interpolant is bounded by
$$
 M(p,W,k)=\frac{(p+1)2^p}{k+1}{p\choose k}h^{-k}.
$$
Use the same distance bound for products of $p-k$ distances and sum the reciprocals of cardinal denominators $h^p i!(p-i)!$.

For $0\le t\le5$, Duhamel expansion around real $(t,d)$ gives
$$
 |\partial_t^a\partial_d^b f|\le 12^a(60+a)^b .
$$
Indeed the absolute coefficients in the increments $x,y$ are majorized by those of $\exp(12x+60y+12xy)$, since all unperturbed segments are unitary and the time-integrated generator changes have these norm bounds. Taking derivatives of the majorant gives the stated inequality by bounding each falling factorial of $a$ by the corresponding power.

Use degrees $P=19$ in $t$ and $D=36$ in $d$. Split the tensor residual as $(1-I_t)f+I_t(1-I_d)f$ and include the nodal errors. For each $(a,b)$ tested in the code, the derivative error is at most

$$
 84^b E(P,12,W,a)
 +M(P,W,a)\big[E(D,60,1/8,b)+10^{-35}M(D,1/8,b)\big]<10^{-3}.
$$

Here $W$ is the time width and $60+P+1+a\le84$. The endpoint test at $d=0$ only needs the time interpolation error and uses $10^{-6}$. All these comparisons use rationals.

For each coordinate rescaled to $[0,1]$ the cardinal polynomial at index $i$ is proportional to $\prod_{j\ne i}((p-j)x-j(1-x))$. The code expands these factors in Bernstein form, scaling the change-of-basis matrix by $(p!)^2$. Differentiation uses forward coefficient differences times degree over width. Bernstein weights are nonnegative and sum to one, so the extrema of the coefficients enclose the polynomial on the full rectangle. This last step certifies intermediate contrasts and times between the sampled nodes.

## Scope and sources

The paired-strobe observation and the five quasienergies are in [Giudici, Surace and Pichler, supplement S5](https://arxiv.org/pdf/2312.16288#page=16). [Wilkinson et al.](https://arxiv.org/abs/2006.06556) analyze the exact automaton. [Perciavalle, Plastina and Lo Gullo](https://arxiv.org/abs/2602.02673) study return trajectories under periodic driving. The five-stage contrast drive here uses the hidden return of [#7376](https://github.com/OpenRSI-Foundation/physics-commons/issues/7376). The original Trotter-angle sweep is a different path. The proof of full continuation is restricted to twelve sites and to the indicated neighborhoods of the peaks. The all-length result controls the first derivative at the automaton point. Neither result asserts that all longer rings preserve the branch throughout, or that a five-level truncation predicts its precise period.
