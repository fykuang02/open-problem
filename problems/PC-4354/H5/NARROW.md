# One narrow energy interval for all separations at fixed momentum

Use [DISTANCE.md](DISTANCE.md) and [MOMENTUM.md](MOMENTUM.md).
Fix $1\le a<2$, $\ell=\lfloor s^{-a}\rfloor$, $m=\ell^2$,
$\epsilon=s^2/m$ and $\lambda=s^2/\ell$. For each allowed plaquette
momentum $k$, **all** the conclusions of [MOMENTUM.md](MOMENTUM.md)
hold in a single interval

$$
 I_k\subset [E_0,E_0+C\epsilon V],\qquad |I_k|\le C'\lambda .
 \tag{1}
$$

The constants are uniform in $k$. The interval can depend on $s,M,k$.
Every unit vector $\psi$ in the resulting subspace therefore satisfies
$\|(H-\langle H\rangle_\psi)\psi\|\le C'\lambda/2$ by the variance
bound for an interval. The estimate does not place the center within
$O(\lambda)$ of the ground energy. No eigenvector is claimed.

The extra issue is that a narrow interval with appreciable weight
for one test may be poor for another. We first concentrate all the
translation-averaged tests in a state of small operator norm. Then a
common resolvent filter approximately preserves them.

## 1. A product state with a feasible exact sector

Repeat the product construction of [MOMENTUM.md, §§1–2](MOMENTUM.md)
with **17** consecutive rows and 17 consecutive columns in the pattern.
Use the same three labels. The proof of (1) there now gives at least
17 mismatches for different translates, so the identity (4) there
applies to terms supported on at most 16 plaquettes.
The number of marked plaquettes is $r=34M-289$. Their count for each
spin differs from $3r/2$ by the constant $-3\cdot289/2$.

Use the same vertical strip fraction $p=16D/m$ and $m$-by-$m$ boxes.
Of the unmarked single plaquettes in the strip reserve
$L=\lceil 8DV/m^2\rceil$ as a buffer, possible for all sufficiently
small $s$ and large $M$. On all other plaquettes use exactly the
product prescription in that construction, including the pattern,
the box states and the remaining $P_i/2$ cells. The spin counts on
this complement of the buffer have means within $DV/m^2+O(1)$ of
$3(V-L)/2$, and variances $O_s(V)$. Subscripts $s$ allow constants
depending on fixed $s$ in estimates used only to take $M$ large.

By Chebyshev's inequality at least half the joint count probability
lies within $C_s\sqrt V$ of each mean, hence one joint value has
probability at least $c_s/V$. The deficits of both counts from
$N_0=3V/2$ for this value lie in $[0,4L]$ for large $M$. Fill the
buffer by a fixed occupation vector with exactly these deficits. This
is possible independently for each spin. Denote the entire product
density matrix by $\eta$ and the desired total count projection by $P$.
Thus $\operatorname{Tr}(\eta P)\ge c_s/V$. The norm obeys

$$
 \|\eta\|\le 2^{-pV+r+L}.
$$

We have not yet conditioned. Each buffer cell changes the energy by
at most a bounded amount and any averaged pair test by at most $C/V$.
The pattern adds only a fixed on-cell cost and an extra $O(M)$ cut
edges. Thus the estimates before dephasing in [MOMENTUM.md](MOMENTUM.md)
give, since $1/m^2\le4\epsilon$,

$$
 \bar E=\operatorname{Tr}(\eta H)\le E_0+C_0\epsilon V,\qquad
 a_d=\operatorname{Tr}(\eta A_d),\qquad
 A_d=V^{-1}\sum_i\operatorname{Re}(D_i^\dagger D_{i+d}) .
$$

Here $D_i=P_iB_iP_i$ and $\operatorname{Re}$ takes the Hermitian
part. For some fixed $\gamma_0>0$, $a_d\ge\gamma_0$ whenever the
torus sup distance of $d$ from zero is at least $m$. Also
$\sum_{i,j}w_iw_j a_{j-i}\ge\gamma_0$ for every set of nonnegative
weights summing to one. Indeed one can average the unconditioned
product over translations. Separated cells in boxes are in distinct
factors and the averaged one-point function is bounded away from zero.
Every buffer cell has definite charge and hence zero one-point function.

## 2. Uniform moments through both projections

In $\eta$, the eighth central moments of $H$ and $A_d$ are respectively
$O_s(V^4)$ and $O_s(V^{-4})$, uniformly in $d$. To see this, expand
$H$ or $V A_d$ into $O(V)$ bounded even terms and center each term.
A term meets at most two product factors. Every factor has at most
$m^2$ cells, and even for a distant displacement each cell belongs to
a bounded number of terms. The graph joining terms meeting the same
factor has bounded degree at fixed $s$, uniformly in $d$. For a word
of length eight join occurrences sharing any factor, including repeated
terms. If a component is a singleton, the expectation vanishes by
factorization and centering. Otherwise there are at most four
components. For each connected component there are $O(V)$ choices of
a first term and $O_s(1)$ choices along a spanning tree for the rest.
There are finitely many word graphs. Each expectation is bounded by
the product of the norms. This proves the stated powers without
assuming that overlapping terms commute.

Both observables commute with $P$. Their positive centered eighth
powers therefore have expectation at most $V/c_s$ times the original
values after conditioning on $P$. The conditioned state still has
the pattern support. Now project to momentum $k$ and normalize as in
[MOMENTUM.md, §3](MOMENTUM.md). Each centered eighth power is a sum
of terms supported on at most 16 cells and is translation invariant,
so its expectation is unchanged by this projection. Denote the resulting
state by $\xi$. Taking eighth roots, with $\|\cdot\|_2$ the
Hilbert-Schmidt norm, gives

$$
 \|(H-\bar E)\sqrt\xi\|_2\le C_s V^{5/8},\qquad
 \|(A_d-a_d)\sqrt\xi\|_2\le C_s V^{-3/8}.
 \tag{2}
$$

Both inequalities hold simultaneously as deterministic bounds on the
same mixed state. No union bound over $d$ is needed here.
Also $\|\xi\|\le (V^2/c_s)2^{-pV+r+L}$.

In this fixed count and momentum sector compress to the band
$[E_0,E_0+(C_0+1)\epsilon V]$ by its spectral projection $J$.
The lost mass is $O_s(V^{-3})$ by the eighth moment about $\bar E$.
Write $\rho=J\xi J/\operatorname{Tr}(J\xi)$, $H_J=JHJ$,
$L_d=JA_dJ$ as operators on the band. The energy estimate (2)
survives with a changed constant because $J$ commutes with $H$.
For the second estimate, cyclicity of the trace gives
$\|(L_d-a_d)\sqrt\rho\|_2 =
\|J(A_d-a_d)J\sqrt\xi\|_2/\sqrt{\operatorname{Tr}(J\xi)}$.
Use
$J(A_d-a_d)J\sqrt\xi=J(A_d-a_d)\sqrt\xi-
J(A_d-a_d)(1-J)\sqrt\xi$. The last term costs only $O_s(V^{-3/2})$.
Consequently

$$
 \|(L_d-a_d)\sqrt\rho\|_2\le C_s V^{-3/8},\quad
 \|\rho\|\le e^{-8DV/m},\quad
 \|[H_J,L_d]\|\le C_1\lambda .
 \tag{3}
$$

The last bound is the numerical-radius estimate (9) of
[DISTANCE.md](DISTANCE.md) applied to the Hermitian matrix
$\mathrm i[H_J,L_d]$ on the band. It is crucial to use the compressed
operators here.

## 3. A common filter

For $T=K\lambda$ with $K$ a large constant, set

$$
 Y_x=(1+\mathrm i(H_J-x)/T)^{-1},\qquad
 p_x=\|Y_x\sqrt\rho\|_2^2 .
$$

Choose a real $x$ maximizing $p_x$ and abbreviate $Y=Y_x$, $p_*=p_x$.
A maximum exists by decay at infinity. By the energy estimate (2) for
$\rho$, half the mass lies within $C_s V^{5/8}$ of $\bar E$.
Partitioning this interval into pieces of length at most $T$ gives
$p_*\ge c_s V^{-5/8}$ by using the center of the heaviest piece.
The resolvent identity now gives, uniformly for every $d$,

$$
 \frac{\|(L_d-a_d)Y\sqrt\rho\|_2}{\sqrt{p_*}}
 \le \frac{C_s V^{-3/8}}{\sqrt{p_*}}
   +\frac{\|Y[L_d,H_J]Y\sqrt\rho\|_2}{T\sqrt{p_*}}
 \le C_s' V^{-1/16}+C_1/K .
$$

Thus the normalized filtered state $Y\rho Y^\dagger/p_*$ has every
mean within $\gamma_0/16$ of $a_d$ for a fixed large $K$ and large
$M$. Its norm has increased by at most a polynomial factor at fixed
$s$. For **any** interval of length $T$ the original mass in $\rho$
is at most $2p_*$, by testing the filter at the midpoint. In the
filtered state the mass beyond $|H_J-x|>BT$ is therefore bounded by
$4\sum_{j\ge B}(1+j^2)^{-1}$ for an integer $B\ge1$, by summing
the two tails in shells of width $T$. Choose $B$ large and fixed.
Sharp projection to the intersection of the band with
$[x-BT,x+BT]$, then normalization, changes the means by at most
$\gamma_0/16$ by the purification bound of [ALIGNMENT.md](ALIGNMENT.md).
This gives (1).

For self-conjugate momentum we may now average with the complex
conjugate. The resulting state in the interval has norm at most
$\exp(-7DV/m)$ for large $M$, with every projected mean within
$\gamma_0/8$ of $a_d$. Apply the sign selection and orthogonal
exclusions of [MOMENTUM.md, §4](MOMENTUM.md) to this interval.
The number of tests is $V$ and the loss through
$\lfloor\exp(2DV/m)\rfloor$ choices is still $o(1)$.
Every unit vector in the selected span has all $A_d$ expectations
within $\gamma_0/4$ of $a_d$. The same derivative bound, translation
invariance and return to the physical operators as in that section
prove both distance and weight conclusions throughout
$|t|\le\tau/\lambda$. This finishes the proof.
