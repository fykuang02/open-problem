# H5 · Uniform order at long distances and its persistence in time

## Statement

Take the parameters and aligned state from [ALIGNMENT.md](ALIGNMENT.md).
The plaquette torus has even side $M$, volume $V=M^2$ and particle count
$N_0=3V/2$ **per spin**. Write $E_0$ for its canonical ground energy and
use the original Hubbard Hamiltonian $H$ throughout. Fix $1\le a<2$ and set

$$
 \ell=\lfloor s^{-a}\rfloor,\qquad m=\ell^2,\qquad
 \epsilon=s^2/m .
$$

There are positive constants $C,b,c,\tau$ such that for all sufficiently
small fixed $s>0$ and all sufficiently large even $M$ there is a subspace
$\mathcal L$ of the exact canonical sector with a real orthonormal basis,

$$
 \dim\mathcal L\ge \exp(bV/m),\qquad
 \mathcal L\subseteq
 {\rm ran}\,{\bf1}_{[E_0,E_0+C\epsilon V]}(H).
$$

Every complex unit vector $\psi\in\mathcal L$ satisfies both bounds below
at every $|t|\le \tau\ell/s^2$. Write $\langle\cdot\rangle_t$ for
expectation in $e^{-itH}\psi$ and $d_\infty$ for the maximum of the two
cyclic coordinate distances in plaquette units. Then

$$
 \operatorname{Re}\langle B_i^\dagger B_j\rangle_t\ge c
 \quad\text{whenever }d_\infty(i,j)\ge m ,
 \tag{1}
$$

$$
 \langle B(w)^\dagger B(w)\rangle_t\ge c,\qquad
 B(w)=\sum_i w_i B_i,\qquad w_i\ge0,\qquad \sum_i w_i=1 .
 \tag{2}
$$

In particular (2) holds for every single square block, including the
whole torus. Short-distance individual pairs need not satisfy (1).
The subspace need not be invariant under $H$. Its spectral width bound
is extensive at fixed $s$ and does not imply a ground-state result.

## 1. Local estimates

Use $P_i,Q_i=1-P_i$ and $K_i$ from [CELL.md](CELL.md), and put
$D_i=P_i B_i P_i$. Let $R$ be a common constant bounding
$\|B_i\|,\|D_i\|$. We use $R=16$ when a numerical choice is needed.
The two states spanning $P_i$ are even and $[D_i,K_i]=0$.
The Hamiltonian splits as

$$
 H=\sum_i K_i+\mu_0(N_\uparrow+N_\downarrow)+e_0 V
       +s\sum_e h_e .
$$

Each $h_e$ is a bounded hopping term odd under parity on either of the
two plaquettes joined by $e$. There are boundedly many terms per
plaquette. For any state $\rho$ set
$q_i=\operatorname{Tr}(\rho Q_i)$ and $q=V^{-1}\sum_i q_i$.
If $P_i F P_i=0$, then

$$
 |\operatorname{Tr}(\rho F)|\le 2\|F\|\sqrt{q_i}.
 \tag{3}
$$

Indeed, expand $F=Q_i F+P_i F Q_i$ and apply Cauchy–Schwarz twice.
Consequently the absolute expectations of the $h_e$ sum to at most
$C_1 V\sqrt q$. Putting half the plaquettes in $g_2$ and half in $g_4$
gives $E_0\le (3\mu_0+e_0)V$. The isolated gap thus gives

$$
 \delta q\le
 \frac{\langle H\rangle-E_0}{V}
 +|\mu_0|\sum_\sigma
 \frac{|\langle N_\sigma\rangle-N_0|}{V}
 + C_1 s\sqrt q .
 \tag{4}
$$

In particular $q=O(s^2)$ whenever the first two terms on the right are
bounded above by $O(\epsilon)$. For a translation invariant state this
also bounds every $q_i$ by $O(s^2)$. All constants below are independent
of $s,M$ once $a$ is fixed. We use $1/m^2\le4\epsilon$, valid for
sufficiently small $s$ since $a\ge1$.

## 2. Independent boxes and an entropy bound

Translate and average the aligned output $\rho'$ of [ALIGNMENT.md](ALIGNMENT.md)
after the twists and before dephasing or count repair
over all plaquette translations. Call the result $\rho_0$. For constants
$D\ge1$ and $u>0$ it has even parity, energy at most
$E_0+D\epsilon V$, and

$$
 |\langle N_\sigma\rangle_{\rho_0}-N_0|\le DV/m^2,\qquad
 \operatorname{Re}\langle B_i\rangle_{\rho_0}\ge u
 \quad\text{for every }i .
$$

By (3) and (4), $\alpha=\langle D_i\rangle_{\rho_0}$ is independent of
$i$ and $\operatorname{Re}\alpha\ge u/2$ for small $s$.

Reserve a vertical strip of width $\lceil pM\rceil$, with
$p=16D/m$. Tile the remaining rectangle by disjoint $m\times m$
boxes, leaving strips of width less than $m$ along the two unmatched
edges. Write $f$ for the total fraction outside the boxes. Then
$p\le f\le p+(2m+1)/M\le 2p$ for all sufficiently large $M$ at fixed $s$.
On each box take the reduced state of $\rho_0$ there. On each remaining
plaquette take the state

$$
 \sigma=\tfrac12\bigl(|g_2\rangle\langle g_2|
                      +|g_4\rangle\langle g_4|\bigr).
$$

Each of the spin sectors $(1,1)$ and $(2,2)$ has probability $1/2$.
Each spin has mean $3/2$, $\langle D_i\rangle_\sigma=0$ and
$\|\sigma\|=1/2$. Importantly, $\langle K_i\rangle_\sigma=0$.
Form the product of these box and single-plaquette states and call it
$\rho_1$. To form this product one may reorder fermion modes by factors.
The factors are parity invariant, so products of even observables on
different factors have factorized expectations and hopping between
factors has zero expectation. Local restrictions preserve parity
invariance, though they may lose exact spin balance.

The energy on terms internal to a box is unchanged. Replacing a discarded
plaquette never increases its $K_i$ term. Its mean count per spin changes
by at most $D/m^2$ because the input was translation invariant. The
chemical potential term therefore costs at most $2|\mu_0|DfV/m^2$ in
total. There are $O(fV+V/m)$ cut hopping terms, including those inside
the discarded region. Each previously had absolute expectation $O(s^2)$
including the hopping amplitude, by (3) and (4) for $\rho_0$. Since
$f\le 32D/m$ and $1/m^2\le4\epsilon$, this gives

$$
 \langle H\rangle_{\rho_1}\le E_0+O(\epsilon V),\qquad
 \|\rho_1\|\le 2^{-pV}.
 \tag{5}
$$

For each spin the mean count differs from $N_0$ by at most $DV/m^2$,
by translation invariance of the original state and the choice of
$\sigma$. The variance is $O(m^2 V)$, since counts on different factors
are independent and a factor of volume $v\le m^2$ contributes at most
$16v^2$.

Translate and average $\rho_1$ over the whole torus, obtaining $\rho_2$.
This second average moves the box grid and strip together. The energy
and the complete joint count distribution are invariant under these
translations. The operator norm cannot increase by convexity. Now
$\langle D_i\rangle_{\rho_2}=(1-f)\alpha$ for all $i$. Two plaquettes
at $d_\infty(i,j)\ge m$ cannot lie in the same box. Under a uniform
translation both lie in boxes with probability at least $1-2f$, giving

$$
 \operatorname{Re}\langle D_i^\dagger D_j\rangle_{\rho_2}
       \ge(1-2f)|\alpha|^2 .
$$

For $D(w)=\sum_i w_iD_i$, Cauchy–Schwarz gives
$\langle D(w)^\dagger D(w)\rangle_{\rho_2}\ge(1-f)^2|\alpha|^2$.
Thus both families of projected pair tests have lower bound
$\gamma=u^2/16$ for all sufficiently small $s$.

## 3. Exact counts and spectral support

Dephase both total spin counts. This leaves the energy and both
families of tests unchanged and cannot increase the operator norm.
Only the bilinear tests are carried forward. The nonzero one-point
expectation used before dephasing is no longer needed.
Retain the sectors with $|n_\sigma-N_0|\le 2DV/m^2$ for both spins.
By the variance bounds and Chebyshev's inequality the discarded mass
is $o(1)$ as $M\to\infty$ at fixed $s$. Renormalization alters all
bounded tests by $o(1)$ uniformly in their indices, including $H/V$,
whose norm is bounded independently of $s,M$.

On each retained sector repair each spin separately, keeping its
probability weight when summing the output sectors, as in
[ALIGNMENT.md](ALIGNMENT.md). Removing one particle uses the channel
$X\mapsto\sum_j c_j X c_j^\dagger/n_\sigma$, and adding one uses
$X\mapsto\sum_j c_j^\dagger X c_j/(4V-n_\sigma)$, over the $4V$ modes
of the indicated spin. The denominator is at least $3V/2$ in the
direction used. A bounded even observable $F$ preserving both counts
changes in expectation by at most $2r\|F\|/(3V/2)$ per step if it is
supported on $r$ modes. This follows by commuting $F$ past a single
creation or annihilation operator in the dual map. The bound extends
by summation to $H/V$ and to all the tests from Section 2 with cost
$O(1/V)$ per step. For the weighted tests, the absolute coefficient sum
is one and each summand is supported on at most 16 modes.

At most $4DV/m^2\le16D\epsilon V$ steps are needed. The restored state
has energy at most $E_0+C_2\epsilon V$ and both bounds at least
$3\gamma/4$, taking $s$ small and then $M$ sufficiently large.
For positive $X$, each step gives output norm at most $3\|X\|$ by
$X\le\|X\| I$ and the sum of the $4V$ single-mode projections in the
numerator. There are at most $(4V+1)^2$ incoming sectors. Consequently
the final operator norm is bounded by

$$
 (1+o(1))(4V+1)^2\,3^{4DV/m^2}\,2^{-16DV/m}.
 \tag{6}
$$

Project to the exact canonical energy interval
$[E_0,E_0+C\epsilon V]$ and renormalize. The discarded mass is at most
$C_2/C$. By projecting a purification, the trace norm change is at most
$2\sqrt{C_2/C}$. Choose $C$ so that $2R^2\sqrt{C_2/C}\le\gamma/4$.
The same projected state retains lower bound $\gamma/2$ for every
test since each has norm at most $R^2$, irrespective of commutation
with the spectral projection. Finally average with the entrywise
complex conjugate in the occupation basis. The Hermitian parts of
$D_i^\dagger D_j$, the weighted tests and the spectral projection
are all real matrices. Thus this average preserves every initial bound
and the spectral support. The number and energy projections commute
with translations, the channels are covariant by summing over all
modes of the selected spin, and the translations are real signed
permutations in the occupation basis.
The resulting translation invariant real density matrix $\rho$ satisfies

$$
 \|\rho\|\le e^{-8DV/m}
 \tag{7}
$$

for large $M$ at fixed small $s$, by (6) and
$16\log 2-4(\log 3)/m>9$ for large $m$. All subsequent uses of (4) are in
this exact sector and spectral interval.

## 4. Time evolution

Let $\operatorname{Re}F=(F+F^\dagger)/2$ for operators and use

$$
 A_d=\frac1V\sum_i \operatorname{Re}(D_i^\dagger D_{i+d}) .
$$

This includes $d=0$. Each $A_d$ commutes with both total counts, with
every $K_i,P_i$, and with parity on each plaquette. For a unit vector
$\phi$ in the canonical spectral interval define

$$
 g(x)=\langle\phi,e^{-ixA_d}(H-E_0)e^{ixA_d}\phi\rangle .
$$

Then $g(x)\ge0$ for all real $x$, $g(0)\le C\epsilon V$, and

$$
 |g''(x)|\le C_3 s^2/V .
 \tag{8}
$$

To see the extra power of $s$, the double commutator has contributions
only from $s h_e$. For each edge at most four summands of $A_d$ meet
its endpoints. The next commutator meets at most three plaquettes in
the union of the first two supports, hence uses at most six summands.
The norm of $[A_d,[h_e,A_d]]$ is therefore at most a constant times
$V^{-2}$, uniformly in $d$. This operator remains odd under parity on
either endpoint $i$. Apply (3) in $e^{ix A_d}\phi$. All $q_i$ are
unchanged along this path because $[P_i,A_d]=0$, and their original
average was $O(s^2)$ by (4). Summing the bound
$O(s\sqrt{q_i}/V^2)$ over edges proves (8).

The quadratic upper bound
$C\epsilon V+xg'(0)+ C_3 s^2 x^2/(2V)$ is nonnegative for every $x$.
Its discriminant gives

$$
 |\langle\phi,i[H,A_d]\phi\rangle|
 \le C_4 s\sqrt\epsilon=C_4s^2/\ell .
 \tag{9}
$$

This holds for mixtures and persists under evolution within the interval.
For $\rho(t)=e^{-itH}\rho e^{itH}$ the derivative of
$\operatorname{Tr}(\rho(t)A_d)$ is $\operatorname{Tr}(\rho(t)i[H,A_d])$.
By translation invariance, in $\rho(t)$ the expectation of each
projected real pair equals that of $A_{j-i}$. The derivative for a
weighted test is a convex combination of these derivatives with
coefficients $w_i w_j$. The same absolute derivative bound therefore
applies in both time directions, even when $\rho(t)$ has complex
entries. Integrating (9), both families retain lower bound $\gamma/4$ on
$|t|\le \tau\ell/s^2$ for sufficiently small fixed $\tau>0$.

We now return to the physical $B_i$. In $\rho(t)$ every $q_i=O(s^2)$
by translation invariance and (4). For $i\ne j$, replace $B_i,B_j$
one at a time by $D_i,D_j$. The difference at each step has zero
compression by the corresponding $P_i$ or $P_j$, hence costs $O(s)$
by (3). For $i=j$ one must instead use

$$
 P_i B_i^\dagger B_i P_i-D_i^\dagger D_i
     =P_iB_i^\dagger Q_i B_iP_i\ge0 .
$$

Replacing $B_i^\dagger B_i$ by its compression costs $O(s)$ by (3).
This gives the required one-sided bound even on the diagonal.
All errors are uniform in $i,j,t$ and remain $O(s)$ after convex
averaging. Thus (1) and (2) hold for $\rho(t)$ with lower bound
$h=\gamma/8$ throughout the stated time interval.

## 5. One subspace for all tests, weights and times

It suffices to use the tests of (1) and, initially, weights in (2)
obtained from all ordered $k$-tuples of sites with repetitions, giving
each entry weight $1/k$. Fix $k\ge2$ with $R^2/k\le h/8$. Each
Hermitian test $F$ has norm at most $R^2$, and $\|[H,F]\|\le C_5$ by
bounded local support for every pair summand and coefficient sum one.
Take a finite time grid on the indicated interval such that any time
is within $h/(8C_5)$ of a grid point. The list $\mathcal T$ of time
evolved tests $e^{itH}F e^{-itH}$ on this grid has cardinality at most
$C_s(V^2+V^k)$ with $C_s$ independent of $V$. Its expectation in
$\rho$ is at least $h$ for every test.

Select real orthonormal vectors successively inside the spectral interval.
For each previously selected vector $\xi$, exclude its span and the real
and imaginary parts of $T\xi$ for every $T\in\mathcal T$, projecting
these parts into the interval first. The spectral projection is real.
If $J$ is the remaining real orthogonal projection, extended complex
linearly, at any stage before $\lfloor e^{2DV/m}\rfloor$ choices
the lost mass is bounded by

$$
 1-\operatorname{Tr}(\rho J)
 \le e^{2DV/m}(1+2|\mathcal T|)\|\rho\|=o(1)
$$

by (7). Thus $\rho_J=J\rho J/\operatorname{Tr}(\rho J)$ has all
expectations at least $3h/4$ and norm at most $2e^{-8DV/m}$.
In a real orthonormal eigenbasis of $\rho_J$ with positive eigenvalues
$\lambda_j$, take $\xi=\sum_j \varepsilon_j\sqrt{\lambda_j}\,v_j$
with independent uniform signs. This unit vector has mean expectation
$\operatorname{Tr}(\rho_J T)$ and variance at most

$$
 2\sum_{i,j}\lambda_i\lambda_j|\langle v_i,Tv_j\rangle|^2
 \le 2\|\rho_J\|\,R^4 .
$$

The first inequality follows by pairing equal unordered index pairs
in the off-diagonal sum. Chebyshev's inequality and a union bound
give a choice with every expectation at least $h/2$. This argument
works uniformly at every step, so the induction reaches the claimed
number of vectors. All off-diagonal matrix elements of every listed
test vanish between different selected vectors, by the exclusions.
Hence every complex unit vector in their span satisfies the same
bounds. The time grid and the commutator estimate reduce the lower
bound by at most $h/8$ at intermediate times.

Finally sample the $k$ sites independently with any probability weights
$w$. For any fixed vector and time, averaging its tuple test gives

$$
 (1-1/k)\langle B(w)^\dagger B(w)\rangle_t
   +k^{-1}\sum_i w_i\langle B_i^\dagger B_i\rangle_t
 \ge 3h/8 .
$$

The second term is at most $h/8$. This proves the two conclusions
simultaneously with $c=h/4$ and, for instance, $b=D$.
