# A ceiling for projected two-site trial operators

The comparison concerns a variational probe of the current. It does not bound the exact conductivity from above. The Hamiltonian has nearest-neighbor blockade, $H=V+\delta N$, where $V$ flips each legal site with amplitude one. All squared norms and inner products use blockaded normalized trace per site in the thermodynamic limit. Write $J=iK_1$ for the energy current, where $K_d$ moves one particle left by $d$ with amplitude $+1$ or right by $d$ with amplitude $-1$, only if the result is legal. Reversing the sign convention for $J$ makes no difference.

For $s>0$ define
$$
\mathcal R_s(Q)=\frac{s^2|\langle J,Q\rangle|^2}
 {\|J\|^2(s^2\|Q\|^2+\|[H,Q]\|^2)}.
$$
Take translation sums of arbitrary one-site and two-site operators sandwiched between the projectors onto legal strings. The two active sites can have any separation. These projectors are part of the definition of the class. The result holds uniformly over all finite linear combinations and by continuity on their closure in the norm in the denominator.

Set $q=(\sqrt5-1)/2$. The following bound holds at **every** detuning.
$$
\sup_{\rm two\ sites}\mathcal R_s(Q)\le
 U(s,\delta)=\frac{s^2 q T}{1+s^2 q T},\qquad
 T=\frac1{2q^3}+\frac{1}{q^2(2q^3+s^2q^2)}+\frac{\delta^2}{2q^3s^2}.
$$
At $\delta=1/2$, the ceilings at $s=1/4$ and $s=1/2$ are below $0.380017791945$ and $0.577549055301$, respectively. See [check_twosite.py](check_twosite.py) for rational interval verification.

## Symmetry and probabilities

One may take $Q$ Hermitian, imaginary in the configuration basis and odd under spatial reflection. First choose a phase so the overlap with $J$ is real. Taking the Hermitian part, then the imaginary part and the reflection-odd part preserves the overlap while contracting the denominator, since $H$ is real and reflection invariant. The imaginary Hermitian matrices on two bits are spanned by antisymmetric transitions. The pair creation and annihilation transition is reflection even. The single-flip transitions reduce, after summing translations and imposing odd parity, to a flip weighted by a difference of occupations. Thus
$$
Q=i(K+L),\quad K=\sum_{d\ge1}w_d K_d .
$$
On removing a particle at $j$, $L$ has real amplitude $\ell_j=\sum_{d\ge2} v_d(n_{j+d}-n_{j-d})$ with the opposite sign on reversal. The nearest-neighbor weight would vanish by blockade.

Condition on a particle at 0, of density $\rho$. Its left and right environments are independent copies in the infinite-volume trace. On either side the first site is zero. An empty site is followed by a zero with probability $q$ and by a one with probability $q^2$. A one forces a zero. These transition probabilities follow, for example, by weighting cyclic allowed words with the product of these probabilities. Every such word of length $L_0$ and particle count $m$ has weight $q^{L_0-2m}(q^2)^m=q^{L_0}$, and the transition matrix is primitive. Write $\eta_d$ for the occupancy at distance $d$ on one side and put
$$
B=\eta_2,\qquad Y=\sum_{d\ge2}v_d\eta_d,\qquad
\mathbb E[Y\mid B]=c+zB .
$$
Here $\Pr(B=1)=q^2$ and $\operatorname{Var}B=q^3$. The conditional expectation fits exactly since $B$ is binary.

A one-step move is legal with probability $q$ and a two-step move with probability $q^2$, requiring respectively an empty site 2 or empty sites 2 and 3. The lowering and raising parts of $L$ give equal squared norms. Orthogonality of the different transitions and $\operatorname{Var}Y\ge q^3z^2$ give
$$
\|J\|^2=2\rho q,\quad \langle J,Q\rangle=2\rho q w_1,\quad
\frac{\|Q\|^2}{2\rho}\ge q w_1^2+q^2 w_2^2+2q^3z^2 .
$$

## Two disjoint parts of the force

For transitions lowering particle number by one, the real matrix $[H,K+L]$ reduces to $[V,K]-\delta L_{\rm lower}$ in that sector. Count also the transposed raising transitions, which have equal squared amplitudes.

**Single removal.** On removing the origin, $[V,K]$ has amplitude $D_{\rm left}-D_{\rm right}$, with
$$
 D=\sum_{d\ge1}w_d D_d,\qquad
 D_d={\bf1}\{d\text{ empty and available after deleting the origin}\}-\eta_d .
$$
Indeed, $VK$ moves the particle to a vacant target then removes it. In $KV$ a different particle is first removed and the particle at the origin replaces it. The full single-removal force is therefore the left minus right difference of $D+\delta Y$.

Here $D_1=1-B$ and $\mathbb E[D_2\mid B]=q(1-B)-B=q-B/q$. For each $d>2$ the conditional mean $\mathbb E[D_d\mid B]$ vanishes. Pair configurations by flipping site $d$ when both of its neighbors are empty. Occupied and available states have equal weight at fixed origin and $B$, and a blocked empty site contributes zero. Conditional variance now gives a contribution to $\|[H,Q]\|^2/(2\rho)$ of at least
$$
 2q^3(w_1+w_2/q-\delta z)^2.
$$

**Two removals and one insertion.** For each occupied origin with next particle to the right at site 3, consider replacing $\{0,3\}$ by $\{2\}$. This event has conditional probability $q^3$. The insertion is legal after the removals, regardless of all other particles. The hop $3\to 2$ commutes on this transition with removing 0, so those two paths cancel. The hop $0\to 2$ is blocked until 3 is removed and gives amplitude of modulus $|w_2|$. No other terms contribute. Include the reflected transitions as well. These transitions are distinct because the insertion site identifies the orientation relative to the two deleted sites. Including reversals gives a further $2q^3w_2^2$ in the same units.

Combining the estimates yields
$$
\frac{s^2\|Q\|^2+\|[H,Q]\|^2}{2\rho}
 \ge s^2 q w_1^2+(s^2 q^2+2q^3)w_2^2+2s^2 q^3 z^2+
 2q^3(w_1+w_2/q-\delta z)^2.
$$
Weighted Cauchy–Schwarz applied to
$w_1=(w_1+w_2/q-\delta z)-w_2/q+\delta z$
bounds the last three terms from below by $w_1^2/T$. This proves the ceiling.

Beating it requires an enlarged trial operator space. It neither diagnoses the long-time exponent nor excludes generation of higher-body operators by the time evolution of a two-site observable.
