# Energy-current memory in detuned Rydberg chains with two blockade radii

Partial result for [Physics Commons PC-6385](https://openrsi.foundation/openrsi-physics/commons/p/PC-006385/).

Ljubotina et al. found a nearly $3/2$ dynamical exponent with nearest-neighbor blockade and quite different behavior when the blockade extends one site farther. Here we ask how much of the energy current persists after averaging over a finite time. We prove a separation between the two chains, including after matching the initial curvature of the normalized current correlator. We also bound what can be captured by projecting the resolvent onto the entire space of projected two-site operators. This is a test of a proposed description of the response. It does not establish an asymptotic exponent.

## 1. Observable and results

Let $R=1,2$. Occupied sites are separated by more than $R$. On this subspace write $h_j=V_j+\delta n_j$, where $V_j$ flips bit $j$ if allowed. Thus $H=V+\delta N=\sum_j h_j$. The flip amplitude, lattice spacing and $\hbar$ are one. Use the uniform trace on legal strings. Take the volume limit first at every fixed time. Inner products of centered translation sums are normalized traces of $A^\dagger B$ divided once more by the length, then taken to this limit.

For the energy current $J$ of these densities put $Z=\|J\|^2$ and define

$$
 P_R(s,\delta)=s\int_0^\infty e^{-st}\frac{\langle J(t),J\rangle}{Z}\,dt,\qquad s>0 .
$$

The argument $s$ is a Laplace rate. A single monotonically decaying exponential current with lifetime $\tau$ would give $s\tau/(1+s\tau)$. No such decay law is assumed here.

**Theorem 1 (finite-time comparison).** At $\delta=1/2$,

$$
 P_1(s,1/2)>P_2(s,1/2) \qquad\text{for every }s\ge 1/4.
$$

| $s$ | Strict lower bound on $P_1$ | Strict upper bound on $P_2$ | Upper bound on the two-site trial value for $R=1$ |
|---|---:|---:|---:|
| $1/4$ | 0.500 | 0.485 | 0.380018 |
| $1/2$ | 0.659 | 0.557 | 0.577550 |

For the whole interval $2/5\le|\delta|\le2$,

$$
 P_1(1/2,\delta)-P_2(3/4,\delta)>1/30 . \tag{1}
$$

In particular this holds with the second rate replaced by $\tfrac12\sqrt{m_2/m_1}$, where $m_R=\|[H,J]\|^2/Z$ is the magnitude of the initial second derivative of the normalized current correlator. With these rates the two correlation curves as functions of $u=st$ have identical initial curvatures. In fact $m_2/m_1<9/4$, and $P_R$ increases weakly with $s$.

**Theorem 2 (limits of two-site trials).** Write $\mathcal L A=[H,A]$. For the nearest-neighbor blockade consider

$$
 \mathcal R_s(Q)=\frac{s^2|\langle J,Q\rangle|^2}
 {Z(s^2\|Q\|^2+\|\mathcal L Q\|^2)} .
$$

The last column bounds the supremum over translation sums of arbitrary operators acting on at most two sites before projection onto the allowed sector, including linear combinations of different separations. There is no range cutoff. At each fixed $\delta$ the supremum is $O(s^2)$ as $s\downarrow0$. The two bounds and their proofs are in [the two-site calculation](twosite.md) and [its low-frequency extension](twosite_low.md). Section 5 explains the implications. In particular a trial supported on more active sites is necessary even to reach the lower bounds in the middle of the table.

**Theorem 3 (a separate large-detuning limit).** At $R=1$ take $|\delta|\to\infty$ with $s|\delta|\to0$ and $s|\delta|^3\to\infty$. The two-site supremum vanishes, whereas

$$
 \liminf P_1(s,\delta)\ \ge\ (7-3\sqrt{5})/8 .
$$

A finite local dressing of a charge of a squeezed XXZ chain proves this result. The corresponding charge equation already fails at the leading nontrivial order for $R=2$. See [large detuning](charge.md). The large-detuning argument is independent of the fixed-detuning certificates.

## 2. Relation to the energy profile

Take $j_b=i\sum_{i\le b<k}[h_i,h_k]$ on the line. Only $k-i\le R$ contribute and $\dot h_j=j_{j-1}-j_j$. We obtain

$$
 J=i\sum_j\sum_{d=1}^R d[h_j,h_{j+d}]=iK .
$$

In this equation the factor $i$ is the imaginary unit. Detuning drops out because different-site occupations commute with the projected flips. Two distinct flips within the blockade can both act in sequence only by first removing a particle and then inserting one. Thus the real antisymmetric $K$ moves a particle left by $d$ with amplitude $d$ and right by $d$ with amplitude $-d$, subject to legality. In particular $[N,K]=0$.

Define $M_R(t)=\sum_x x^2 C(x,t)$ for the connected correlation in the question, without taking absolute values. Write $G(x,t)=\langle j_x(t)j_0\rangle_c$ with the local state expectation. By stationarity, applying one derivative to each time gives $\partial_t^2 C(x,t)=G(x-1,t)+G(x+1,t)-2G(x,t)$. Hence $M_R''(t)=2\langle J(t),J\rangle$. The first derivative at zero vanishes since all $h_j$ are real symmetric. Consequently

$$
 B_R(t)=\frac{M_R(t)-M_R(0)}{Zt^2}
 =\frac{\|\int_0^t J(v)\,dv\|^2}{Zt^2}\in[0,1],\qquad
 P_R(s,\delta)=\int_0^\infty \frac{s^3 t^2 e^{-st}}{2} B_R(t)\,dt . \tag{2}
$$

Here and below the current, $Z$ and $B_R$ refer to the chosen radius and detuning. Thus (1) implies that for every detuning in that interval there exists $1\le t\le18$ for which $B_1(t)-B_2(2t/3)>0.01$. Indeed the weight in (2) at $s=1/2$ outside this interval has mass below 0.021, by the elementary gamma tail $e^{-x}(1+x+x^2/2)$ at $x=st$. The same statement holds with the argument $2t/3$ replaced by $t\sqrt{m_1/m_2}$ at a possibly different time. This is an existence statement about normalized second moments. It does not order the unnormalized widths.

For the limits here one may extend each projected flip to a bounded finite-range spin operator by multiplying by projectors on the $2R$ surrounding sites. The legal sector is invariant. The infinite-temperature state has exponential spatial clustering by the primitive finite-state process below. For disjoint local observables only their diagonal entries contribute to the equal-time trace. The [finite-range Lieb–Robinson bound and construction of the dynamics](https://arxiv.org/pdf/1004.2086), Sections 2–3, then justify the spatial sums and time derivatives on compact time intervals. In detail, truncate the evolved operator to radius $\lfloor|x|/2\rfloor$ with exponentially small error at fixed time, use clustering on the remaining separated supports and repeat with its first two local commutators. This gives summable tails even with the $x^2$ factor. The same bounds yield the per-length trace limit of current correlations. Their absolute value divided by $Z$ is bounded by one by Cauchy–Schwarz, allowing the volume limit inside the Laplace integral.

## 3. A cancellation specific to the nearest blockade

Let $q$ be the root in $(0,1)$ of $q+q^{R+1}=1$. After an occupied site the next $R$ sites are forced empty. At every subsequent free step choose zero with probability $q$ and one with probability $q^{R+1}$. Every legal cyclic word has probability weight $q^L$ under this transfer rule, since a one accounts for itself and $R$ forced zeros. The primitive transfer matrix therefore gives the uniform trace locally in the limit. Conditional on an occupied origin, consecutive gaps are independent with $\Pr(g=k)=q^k$ for $k\ge R+1$, on both sides. The density is $\rho=1/(R+1+q/(1-q))$.

A left move by $d\le R$ needs $d$ more empty sites after the forced ones. By orthogonality of distinct transitions,

$$
 Z=2\rho\sum_{d=1}^R d^2q^d .
$$

Count the number-lowering transitions of $[V,K]$ and double the squared norm by transposition. For a single removal at the origin the amplitude is $f(g_L)-f(g_R)$ with $f(g)=\sum_{d=1}^R d\,{\bf1}_{g>R+d}$. These paths move the particle to an available site and remove it. In the other ordering an existing particle would have to be within $R$ of the origin. For two removals at $0,g$ and an insertion at $a$, differing orders cancel if the destination is near only the moving particle. If both particles block it, only removal before hopping works. Then $R+1\le g\le2R$, $g-R\le a\le R$, and the two contributions sum to $2a-g$ up to overall sign. No third particle can obstruct this interior point.

For $R=1$ these amplitudes all vanish. For $R=2$ the pair at spacing three has two unequal paths for each of the two interior destinations, giving amplitudes of modulus one. In total,

$$
 Zm_R=4\rho\,\mathrm{Var}(f)+2\rho\sum_{g=R+1}^{2R}q^g
 \sum_{a=g-R}^R(2a-g)^2 .
$$

Using $\mathbb Ef=\sum d q^d$ and $\mathbb Ef^2=\sum_{d,e}de\,q^{\max(d,e)}$ gives $0.763<m_1<0.765$ and $1.666<m_2<1.669$ independently of detuning. These initial curvatures motivate the comparison. The proof of persistence at finite rates needs the following additional estimates.

## 4. Proof of the finite-rate comparison

Work first in finite volume. The Liouvillian $\mathcal L$ is self-adjoint in the complex Hilbert–Schmidt inner product. With $\mu$ its probability spectral measure in $J/\sqrt Z$, the two signs of each energy difference have equal weights. Consequently

$$
 P_R=\int\frac{s^2}{s^2+\omega^2}\,d\mu(\omega).
$$

This proves monotonicity in the rate. The unitary $(-1)^N$ maps $H_\delta$ to $-H_{-\delta}$ and fixes $J$, so the response is even in detuning. Put $D_s(X)=s^2\|X\|^2+\|\mathcal LX\|^2$. Cauchy–Schwarz in the positive metric $s^2+\mathcal L^2$ gives, for any two nonzero trials,

$$
 \frac{s^2|\langle K,X\rangle|^2}{Z D_s(X)}
 \le P_R \le 1-\frac{|\langle K,\mathcal LY\rangle|^2}{Z D_s(Y)} . \tag{3}
$$

Indeed $1-P_R$ is the quadratic form of the same inverse metric on $\mathcal L K/\sqrt Z$. Multiplication by $i$ has no effect on these quotients. The finite-volume lower optimum is attained by the inverse metric acting on $K$. We only use inequalities for explicit local densities, so no interchange of optimization and volume limit is necessary. Both numerators are independent of $\delta$ for fixed trials because $[N,K]=0$.

### Exact local algebra

The integer certificate [certificate.py](certificate.py) uses the following basis and rules. For legal finite occupied sets $a,b$ denote by $E(a,b)$ the translation sum of a map replacing the occupied sites $b$ by $a$. It acts on every $b\cup W$ with spectators $W$ disjoint from $a\cup b$, if input and output are both legal. Sites common to $a,b$ are occupied pins. Shift the leftmost pin in the union to zero. Use all nonempty unions in the stated span of consecutive sites. Project onto odd reflection about the midpoint of the hull, then onto transpose sign $-1$ for $X$ or $+1$ for $Y$. Discard zero and duplicate orbits. Normalize the first coefficient to one. The span counts pins and intervening sites. Blockade projectors can extend beyond it.

The number commutator multiplies $E(a,b)$ by $|a|-|b|$. For the flip commutator use the following left-action list and subtract the transpose of the list for $E(b,a)$.

1. Remove each $k\in a$. Set $u=a\setminus\{k\}$. Add $(-1)^{|v|}E(u\cup v,b\cup v)$ for every legal subset $v$ of the closed radius-$R$ neighborhood of $k$ whose sites are farther than $R$ from $u\cup b$. This inclusion-exclusion requires that the intermediate particle at $k$ was legal. It also excludes an extra spectator at $k$ itself.
2. Create at each $k$ farther than $R$ from $a$ and at distance at most $R$ from $b$, adding $E(a\cup\{k\},b)$. This includes $k\in b$. A site far from both sets acts identically before and after the replacement and cancels. Removal of a spectator also requires that it be far from both sets and is covered by this cancellation.

For a trace inner product, align the **ordered** changes $(a\setminus b,b\setminus a)$ of the two words. Unequal changes give zero. Nonempty changes allow just one relative shift. The union of the common occupied pins of both words must be legal. Let $p_1<\dots<p_k$ be the distinct sites in the union of all pins after alignment. Each spectator must avoid the radius-$R$ neighborhoods of all these pins, including sites used only at the output. Write $F(n)=1$ for $n\le0$ and $F(n)=F(n-1)+F(n-R-1)$ otherwise for the number of open strings. The inner product for this alignment is

$$
 \rho q^{p_k-p_1}\prod_{j<k}F(p_{j+1}-p_j-1-2R). \tag{4}
$$

To see this, on a large ring multiply the same gap counts including the closing gap and divide by the dimension of the legal sector. Relative to a single occupied pin with probability tending to $\rho$, the closing factor has lost $p_k-p_1$ sites. The primitive recursion gives the ratio $q^{p_k-p_1}$. For two diagonal words sum instead over all relative translations with intersecting hulls, requiring the union legal. For disjoint hulls the internal gap products and the exterior gaps are unchanged if either word is reflected within its own hull. Thus all omitted contributions cancel in these odd sums. This cancellation is used only on the odd subspace.

### Checking the inequalities

The two smaller spans are 8 and 10 sites respectively (462 and 439 trials). The larger ones are 9 and 11 (1,203 and 973). A sparse linear solve selects each trial by applying the inverse trial metric to the linear functional in the numerator of (3). The code scales it by $10^6$ and rounds to an integer vector. Only this vector enters verification. Formula (4) without its common factor $\rho$ is a polynomial in $q$ with integer coefficients. The program brackets $q$ by bisection at resolution $10^{-35}$ and encloses all powers by directed integer rounding. It uses the lower endpoint of each positive overlap and upper endpoints for all costs. No eigenvalue, residual or floating-point optimizer tolerance is assumed in the proof.

* For (1), on each detuning interval of width $1/20$ choose the trial at the midpoint. For fixed trial the force cost is convex in detuning, so use the larger endpoint cost. The smallest certified gap exceeds $1/30$. The smaller spans suffice for this step and for the row at $s=1/2$.
* At $\delta=1/2$ use the larger spans. Write $t=s^2$ just for this paragraph. For fixed trials the bounds are $t/(a+bt)$ and $1-1/(c+et)$ with positive rational coefficients rounded conservatively. The numerator of their difference after clearing denominators is
$$
 a(1-c)+(c+b-bc-ae)t+e(1-b)t^2.
$$
  Since $b\ge1$ by Cauchy–Schwarz, positivity at both endpoints suffices. The successive rate endpoints are $1/4,1/3,1/2,3/4,1,3/2,2,3,4$. Choose each trial at the arithmetic midpoint in $s$. For $s\ge4$ use $X=K$ with the exact $b=1$ and fix the upper trial at 4. The resulting line is positive at 16 and has positive slope.

The output is in [check_output.txt](check_output.txt). The [ring test](test_ring.py) independently constructs the Hamiltonian from bit flips and checks the local rules, with the exact finite closing gap, for selected smaller spans. It is a consistency check. The proof uses (3)–(4) in the infinite-volume limit.

## 5. Physical interpretation and limits

At $s=1/4$ even the best projected two-site trial falls short of the full response by more than 0.119. For example, optimizing the range of an exchange current cannot recover this much memory. This concerns the optimal lower variational value in (3). The exact time evolution of the original two-site current is free to generate more complicated operators.

There is also a conditional statement independent of fitting a power law. If $M_1(t)-M_1(0)$ is unbounded, the fraction of the response captured by these trials tends to zero as $s\downarrow0$. Indeed the infinite-volume normalized current is a continuous positive-definite function with a probability spectral measure (equivalently take weak limits of finite-volume measures, tight by the second moment). Equation (2) gives

$$
 M_1(t)-M_1(0)=Z\int \frac{2(1-\cos\omega t)}{\omega^2}\,d\mu(\omega)
$$

with integrand $t^2$ at zero. A finite inverse second moment would bound the right side uniformly. Thus unbounded growth forces $P_1(s,\delta)/s^2=\int(s^2+\omega^2)^{-1}d\mu\to\infty$ by monotone convergence. The two-site ceiling divided by $s^2$ stays bounded.

The [original paper](https://arxiv.org/pdf/2210.01146), Sec. V, Fig. 5 and Appendix E, motivates the radii and detunings tested here. [Jiang et al.](https://arxiv.org/pdf/2605.19281) also study the temperature dependence of the crossover. The present comparison uses the uniform trace and all positions, including the outer peaks. A nonzero difference in normalized current memory need not imply different limiting exponents. Equation (1) does rule out a single normalized current curve related by constant time rescaling, since the curvature fixes that rescaling. It cannot determine whether the central profile eventually approaches the stationary KPZ shape, how long the observed regime lasts, or whether the large-detuning mechanism dominates at $\delta=1/2$.
