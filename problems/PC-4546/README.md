# A uniform polynomial-time strong-disorder law for the number entropy

**Partial solution of [PC-4546](https://openrsi.foundation/openrsi-physics/commons/p/PC-004546/).** For every fixed power of the disorder we can follow the thermodynamic number entropy up to that time, including an explicit leading coefficient for its apparent plateau. This leaves open the limit at fixed disorder and arbitrarily late times.

## 1. Statement

Use $w=W/J$, $\tau=Jt$ and dimensionless Hamiltonian
$$
 D+V=\sum_i b_i n_i+\sum_i\left[
 (n_i-\tfrac12)(n_{i+1}-\tfrac12)
 +\tfrac12(S_i^+S_{i+1}^-+S_i^-S_{i+1}^+)\right],
$$
where $n_i=S_i^z+1/2$ and the $b_i$ are iid uniform on $[-w,w]$. A scalar energy was dropped. The cut is between sites 0 and 1. Average the Shannon entropy in natural units for each individual evolved spin configuration over disorder and uniformly sampled zero-magnetization basis states. Denote its thermodynamic limit by $s_w(\tau)$. Write $h(p)=-p\log p-(1-p)\log(1-p)$.

For every fixed $K>0$,
$$
 \lim_{w\to\infty}\sup_{0\le\tau\le w^K}
 \left|w s_w(\tau)-F(\tau)\right|=0,\qquad
 F(\tau)=\frac14\int_{\mathbb R} h\left(
 \frac{\sin^2(\tau\sqrt{1+x^2}/2)}{1+x^2}\right)\,dx .
 \tag{1}
$$
Consequently along any $\tau(w)\to\infty$ within that window,
$$
 s_w(\tau(w))=\frac{G+\pi/2-3/2+o(1)}{w},
 \qquad G=-\int_0^{\pi/4}\log(\tan v)\,dv .
 \tag{2}
$$
The coefficient is about $0.986761921$. The order of limits matters. For example if an eventual increase makes $w s_w$ exceed this level by a fixed positive amount at a sequence of diverging times, those times must exceed every fixed power of $w$ as $w\to\infty$.

The idea of using individual resonances and a two-state Hamiltonian already appears in [Ghosh and Žnidarič](https://arxiv.org/pdf/2112.12987). The issue addressed here is the error made in the full interacting chain, uniformly on polynomial windows. Directly replacing the energy splitting by its leading value in an oscillating phase does not give this uniformity.

## 2. Thermodynamic limit and entropy bookkeeping

Use the change $M$ of the initial left charge $Q$ as the integer readout. Entropy is unchanged by the shift. The operator $Q(\tau)-Q$ has norm at most $|\tau|/2$ by integrating the sole crossing current. Thus $\mathbb E(M^2\mid b,\text{initial state})\le\tau^2/4$. The entropy of any integer law with second moment $m$ is at most $\tfrac12\log(2\pi e(m+1/12))$ by adding independent uniform noise of width one and using Gaussian maximal entropy. A subdistribution of mass $q$ obeys the same bound after conditioning with second moment at most $m/q$. Thus if two laws of second moment at most $m$ have total variation $q$, their entropies differ by at most
$$
 h(q)+\tfrac q2\log(2\pi e(m/q+1/12)).
 \tag{3}
$$
Split into the common part and two residual parts and apply the mixing inequalities in each direction. In the time window we may use $C_K q(1+\log w+|\log q|)$ whenever $m\le C(1+w^{2K})$.

At fixed time the characteristic function in the initial product state is the expectation of $e^{iH\tau}e^{-iH_\theta\tau}$, with $H_\theta=e^{i\theta Q}H e^{-i\theta Q}$. The difference of the Hamiltonians is on the cut bond alone. Its interaction-picture evolution is approximable in operator norm by a fixed finite interval uniformly in the system size. One elementary proof uses the on-site rotating frame, followed by the time-ordered commutator series on a short time step. At order $j$ only overlapping adjacent bonds contribute, with at most $C^j(j+2)!$ ordered sequences, and the time integral contributes $|\tau|^j/j!$. For any fixed initial support the extra factorial shift is fixed. A convergent short step therefore gives uniform local approximation, which iterates to fixed time by isometry, taking a finite-support approximation at each step. Integrating the local perturbation gives the same property for the relative unitary. The bound is uniform in $\theta$.

Fourier inversion gives uniform local approximation for any fixed finite list of readout probabilities. Truncating the remaining tails gives uniformly small entropy error by the second moment and the conditional estimate above. Finally the half-filled ensemble on each fixed block tends to the independent fair spin ensemble by sampling without replacement. This proves existence and justifies using fair spins in the local computations after taking the thermodynamic limit.

## 3. A finite-order reduction near one cut

Here are details to control arbitrarily large fixed $K$ without diagonalizing the chain. Choose an integer $m>5(K+4)$, and a finite block $B$ centered on the cut, with at least $10(m+2)$ sites on each side. Constants below may depend on this block. Define the gaps $d_v=\sum_{i\in B} v_i b_i$ for nonzero $v\in\{-1,0,1\}^B$ with zero sum, identifying $v$ and $-v$. They include all field differences of charge-preserving local matrix units in $B$.

Keep either no exceptional vector or just one, denoted $r$. Assume all remaining gaps have modulus at least $g\gg1$. We claim a charge-preserving unitary $U$ on $B$ with $\|U-I\|\le C_m/g$ gives
$$
 U H U^*=D+\sum_{j=1}^m Z_j+R,\qquad
 \|R\|\le C_m g^{-m}.                                       \tag{4}
$$
Here $Z_1$ includes unchanged exterior terms. Each $Z_j$ is a sum of interval terms of length at most $j+1$, each bounded by $C_m g^{1-j}$. Every retained term supported inside $B$ is diagonal or has change vector $\pm r$. Terms meeting the exterior are unrestricted. The first-order interior terms are precisely the diagonal exchange and any allowed nearest-neighbor swap with vector $\pm r$.

For a direct construction introduce a formal variable $u$ multiplying $V$. At step $j$ collect degree-$j$ terms, decomposed into connected intervals, and let $F_j$ consist of their interior, off-diagonal, nonexceptional matrix units. On each interval set $(S_j)_{\alpha\beta}=(F_j)_{\alpha\beta}/(D_\alpha-D_\beta)$ on those units and zero elsewhere. It is anti-Hermitian, is supported in $B$, and $[S_j,D]=-F_j$. Conjugate by $e^{u^jS_j}$. Earlier degrees are unchanged. Commutators of disjoint intervals vanish and overlapping intervals add their lengths minus at least one. Counting a bond as degree one and a field as zero proves the support assertion inductively.

More precisely each order-$j$ interaction coefficient is a finite sum of products with $j-1$ inverse gaps and fixed matrix elements. In terms involving $D$ the innermost commutator with a generator is exactly $-F_l$ at its step $l$, removing the large field rather than estimating it by $w$. This proves the asserted powers, also giving a derivative bound $C_m g^{-j}$ for degree-$j$ interaction coefficients with respect to any one field for $j\ge2$, at fixed choice of the exceptional class. For the tail at $u=1$, use the absolutely convergent exponential series of each of the finitely many conjugations. In the terms from $D$ first use the exact innermost commutation above. From $V$ only finitely many bonds touching $B$ can enter a nonempty nested commutator. Each subsequent generator of degree $l$ costs at most $C_m g^{-l}$, with factorial divisors from the exponentials. All omitted orders thus sum to at most $C'_m g^{-m}$ uniformly in system size. This also proves the estimate on $U$.

On an initial basis vector the evolution with $D+\sum Z_j$ alone differs in norm from the original evolution by at most
$$
 \eta_g=C_m(g^{-1}+w^K g^{-m})\le C'_m/g
 \quad(g\ge w^{1/5}).
 \tag{5}
$$
Use Duhamel and the two end rotations. When the retained evolution transports no charge the probability of a wrong readout is bounded by $\eta_g^2$. In the two-level case the total variation error is at most $\eta_g$. This distinction will be important.

To see the two-level structure, only intervals crossing the cut can change $Q$. Such nondiagonal intervals require $\pm r$ with nonzero sum on the left, and all flipped sites then lie within $m+1$ sites of the cut. Every retained nondiagonal term meeting those sites has the same change vector up to sign. Its diagonal spectator spins, as well as those in every diagonal term touching the flipped sites, lie within $2(m+1)$ of the cut and are frozen unless flipped by $r$ itself. Indeed terms reaching outside $B$ cannot meet this inner slab. For a given product configuration the pair of compatible flipped patterns is unique. With the local spectators fixed, the two patterns form an invariant two-state system, or the original pattern is inactive. The exterior dynamics is identical in the paired sectors since terms touching a flipped site have already been included. The readout in the active case has two different integer values. This reasoning uses the truncated dynamics in (4) and incurs only (5) for the true dynamics.

## 4. Disorder counting and elimination of other resonances

Put $a=w^{1/5}$ and $b=w^{1/2}$. Each gap has density at most $1/(2w)$ by fixing all but one spin field. Two different gap classes have joint density at most $1/(4w^2)$, since two columns of their integer coefficient matrix have nonzero determinant. All counts of gap classes below are finite constants depending on $m$.

* If every gap exceeds $a$ in modulus, take $g=\min_v|d_v|$ and no exception. The entropy cost averaged over this event is at most $C_m w^{-1}\int_a^{C_m w} u^{-2}(1+\log w)\,du=o(w^{-1})$ by (3)–(5).
* If some gap is at most $a$ and another at most $b$, the event has probability $O_m(ab/w^2)$. The crude entropy bound $O_K(1+\log w)$ suffices.
* Otherwise exactly one gap has modulus at most $a$ and all others exceed $b$. Use that gap as the exceptional class with $g=b$. The mean entropy error in (5) is at most $C_m(a/w)(1+\log w)/b=o(w^{-1})$.

In the last case an active class other than the central swap has zero first-order off-diagonal coupling. Its two-state diagonal difference is $\pm d_r+c+O_m(b^{-1})$, with $c$ in a fixed finite set from the Ising terms. The off-diagonal entry is $O_m(b^{-1})$. Outside the union of intervals $|\pm d_r+c|<b^{-1/2}$ the transition probability is at most $C_m/b$ for all times by the exact two-state formula. The small intervals have total probability $O_m(b^{-1/2}/w)$ and on them the truncated entropy is at most $\log2$. All these contributions are $o(1/w)$. A swap away from the cut by itself preserves $Q$.

## 5. Uniform treatment of the resonant bond

Opposite central occupancies have probability $1/2$ in the thermodynamic ensemble. Order the two patterns as $10,01$. With $d=b_0-b_1$, their diagonal difference and twice the absolute off-diagonal entry are
$$
 X=d+c+O_m(b^{-1}),\qquad Y=1+O_m(b^{-1}),\qquad
 c=n_{-1}-n_2.
$$
The exchange bond itself has the same diagonal value on both patterns. Derivatives of the errors in $d$ with $b_1$ fixed are $O_m(b^{-2})$ by (4). The two-readout entropy is
$$
 h\left(\frac{Y^2}{X^2+Y^2}
           \sin^2\left(\frac{\tau}2\sqrt{X^2+Y^2}\right)\right).        \tag{6}
$$
Replacing $X,Y$ directly inside the phase could fail for large $\tau$. The following integral argument handles that problem.

First restrict to $|d|\le M$ fixed. For $M$ large the omitted part up to $a$ costs at most $Cw^{-1}\int_M^\infty(1+\log u)u^{-2}du$ by the transition envelope, uniformly in time. Condition on all fields but $b_0$. For each fixed $M$ the full interval $[-M,M]$ of $d$ is available, with all other gaps exceeding $b$, except for a set of conditioning fields of probability $O_m((b+M)/w)$. Indeed boundary loss occurs only for $b_1$ near an endpoint, and substituting $b_0=b_1+d$ leaves a nonzero integer coefficient in each other gap. This gives the bound by a union estimate. The contribution lost from these conditioning fields is $o(1/w)$ since the $d$ interval has bounded length and conditional density $1/(2w)$.

Exclude $|d+c|<\rho$ at a cost $O(\rho/w)$. On each remaining interval set
$$
 x=\operatorname{sgn}(d+c)\sqrt{X^2+Y^2-1}.
$$
For fixed $\rho,M$ this is a monotone change of variable $C^1$-close to $d+c$ uniformly over the good conditioning fields, as $w\to\infty$. It preserves the phase exactly. The prefactor becomes $Y^2/(1+x^2)$, uniformly close to $1/(1+x^2)$. Uniform continuity of $h$ and boundedness of the integrand control the prefactor, Jacobian and endpoint changes for every $\tau$. Send $w\to\infty$, then $\rho\downarrow0$ and $M\to\infty$. The full-line integral is independent of $c$. Combining the conditional density with the probability of opposite central occupancies gives precisely $1/(4w)$ times that integral. This proves (1).

## 6. The constant

On compact $x$ intervals away from zero, the frequency $\sqrt{1+x^2}$ is monotone on each side. Changing to frequency and approximating the continuous periodic integrand uniformly by trigonometric polynomials gives its phase average as $\tau\to\infty$. The same small-neighborhood and tail bounds as before remove the restrictions. For $0<q<1$ let $I(q)=\int h(q/(1+x^2))\,dx$ on the line. Differentiation gives
$$
 I'(q)=2\pi\log(1+\sqrt{1-q})-\pi\log q .
$$
For example, differentiating $\int\log(x^2+r^2)/(1+x^2)\,dx$ in $r>0$ gives $2\pi/(1+r)$ by partial fractions, with the value at $r=0$ zero by inversion. Thus
$$
 I(q)=2\pi\big[q\,\operatorname{artanh}\sqrt{1-q}+1-\sqrt{1-q}\big].
$$
The phase average is $(2\pi)^{-1}\int_0^{\pi/2}I(\sin^2 v)\,dv$. Integrating $\sin^2 v\,\operatorname{artanh}(\cos v)$ by parts gives $G-1/2$, which proves (2).

## Reproduction and limitations

Run `python -I -B check.py` with NumPy and SciPy. [Output](output.txt) checks the two-state formula, $I(q)$, and direct double quadrature against (2). The project has no checking program. The [review, pp. 44–45](https://arxiv.org/pdf/2403.07111#page=44), [number-entropy observations](https://arxiv.org/abs/2003.04849) and [resonance interpretation](https://arxiv.org/abs/2112.12987) provide context. The theorem concerns the entropy of each readout law before averaging. Neither the entropy of time-averaged probabilities nor saturation for any specific finite $W/J$ follows. Constants depend on the chosen power $K$ through a finite block and give no useful precise onset estimate at moderate disorder.
