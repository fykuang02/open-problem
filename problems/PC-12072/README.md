# PC-12072 · Patterned blockade oscillations beyond the second-order time scale

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012072/) · Partial result for static site-dependent Rabi frequencies

For each **fixed integer $q\ge3$**, both triangular and kagome arrays admit a periodic pattern of nonzero drives with the following properties. The slow flips have amplitude $\epsilon$. All fast amplitudes can lie in $[1,1+\delta]$ for any fixed $\delta>0$. The contrast between fast and slow sites is still large.

* From a product preparation, a periodic subset of density $1/[3(q+1)^2]$ undergoes full-contrast density oscillations, up to error $C_q(\epsilon+\epsilon^{q+1}|t|)$. Thus every cycle has order-one contrast for at least $c_q\epsilon^{-(q+1)}$ cycles. The entire fast-sublattice average has a smaller, size-independent contrast.
* From **every fast site initially excited**, the same untuned pattern gives synchronized high and low densities on the entire fast sublattice at a positive fraction of the reference cycles out to this same scale. The fraction depends on the design. There may be gaps.
* With $q=3$, kagome admits a static order-$\epsilon^2$ correction giving consecutive full-sublattice cycles through times $c\epsilon^{-4}$. On triangular arrays the second-order shift has an irreducible three-spin term. Even after any fixed periodic order-$\epsilon^2$ onsite retuning, the mean fast occupation loses more than $1/9$ at some nominal return on the $\epsilon^{-2}$ time scale in the limit. This last claim concerns the specified patterns and preparation.

All bounds are uniform in both linear dimensions on sufficiently large compatible tori. The design changes with $q$. There is no assertion of an infinite lifetime for one fixed pattern.

## Model and frequencies

Let $F_j=X_j Q_j$ with $Q_j=\prod_{l\sim j}(1-n_l)$ on the nearest-neighbor blockade space. Write

$$
H=H_0+\epsilon V+\epsilon^2 W,\qquad
H_0=\sum_{a\in A}m_a F_a,\quad V=\sum_{b\notin A} F_b,\quad W=\sum_{a\in A}d_a F_a.
$$

$W=0$ unless specified. The fast sites $A$ form an independent set of size $N/3$, and every slow site has fast neighbors. Take $T=q+1$.

* In triangular coordinates with steps $(1,0),(0,1),(1,-1)$ and their negatives, use $A=\{(x,y):x-y=0\bmod 3\}$. Label a fast site by its two coordinates in the basis $(1,1),(-1,2)$ reduced modulo $T$.
* For kagome use the line graph of honeycomb with edges from black $(i,j)$ to white $(i,j),(i+1,j),(i,j+1)$ of types $0,1,2$. Take type zero as $A$, labeled by $(i,j)\bmod T$.

There are $T^2$ equally frequent labels. Two distinct copies of one label have graph distance at least $2T$. For the triangle this follows by scaling a nonzero vector of $A$, whose minimum graph length is two. On kagome a shortest line-graph path alternates transitions sharing black and white vertices. Only a white transition changes the black coordinates. A positive unit change in a coordinate needs a nonzero type before the transition, and a negative change needs a nonzero type after it. Starting and ending on type zero, changes of either given sign in one coordinate thus number at most half the path length.

Index the labels by $r=0,\ldots,T^2-1$ and set

$$
m_r=\frac{D+3^r}{D+1},
\qquad D\text{ even},\quad D>2\sum_r3^r.
$$

Increasing $D$ gives the desired fast spread. One can also use $D=0$ for simpler unscaled frequencies. On distinct labels, any relation $\sum_r u_r m_r=0$ with $u_r\in\{-2,-1,0,1,2\}$ is trivial. For positive $D$ the offset first forces $\sum u_r=0$. Then the largest nonzero digit dominates the sum of all smaller ones, also proving the $D=0$ case. Reference cycles have length $P=\pi(D+1)$, so every bare fast occupation inverts at $P/2$.

## Why the normal form conserves each local fast label

Here a finite-order calculation suffices. Use formal conjugations through degree $q$ in $\epsilon$. The $F_a$ commute, with eigenvalues $-1,0,1$. Decompose each elementary slow flip into joint commutator modes $B$ satisfying $[F_a,B]=u_a B$. This is just projection onto left and right eigenspaces. Only fast neighbors of the flip can carry a nonzero index. Its modes are supported on the flip star and the stars of its fast neighbors. Outside the flip center and the adjacent fast sites, the added slow variables enter diagonally. The terms of $W$ have zero indices.

For a mode of frequency $\omega=\sum_a m_a u_a$ the commutator with $H_0$ is $\omega B$. At step $j$, take the order-$j$ coefficient $A_j$ of the current Hamiltonian, set $S_j=\sum_{\omega\ne0}(A_j)_\omega/\omega$ and conjugate by $\exp(\epsilon^j\operatorname{ad}_{S_j})$, discarding degrees above $q$. Here $\operatorname{ad}_S(B)=[S,B]$. The generator is anti-Hermitian and $[S_j,H_0]$ removes the nonzero frequencies. Write $\mathcal T$ for the composed map and

$$
\mathcal T H=H_0+\sum_{j=1}^q\epsilon^j D_j\pmod{\epsilon^{q+1}}.
$$

The following locality details are important.

1. Each resulting term is a nested commutator of elementary modes with at most $j$ centers at order $j$. A commutator with $H_0$ just multiplies a mode by its frequency. Frequencies and joint indices add under brackets. A nonzero result has each joint index of magnitude at most two by the three eigenvalues of $F_a$.
2. Elementary modes whose centers are farther than two steps apart commute. The only possible overlaps are diagonal slow spectators. The same assertion holds for $W$ centers. Hence the centers of a nonzero bracket form a connected set with links of length at most two. All fast sites appearing in its support have diameter at most $2j$, since each lies within one step of a center.
3. Repeated frequency labels cannot occur among those fast sites. A zero frequency forces **all** joint indices zero. Thus every retained summand of every $D_j$ commutes with every $F_a$, even in partially blocked backgrounds and despite global degeneracies.

At fixed order, the number of connected terms meeting any fixed star is bounded independently of volume by bounded degree. The finite mode splits and all nonzero denominators are also controlled by the fixed design. These facts apply to the inverse formal map acting on any fixed local observable. No convergence of an extensive perturbation series is needed.

## Conditional frequencies give a uniform-in-time estimate with linear error growth

Fix a fast site $a$, let $B$ contain the fast sites within $2q+2$ steps of it, and put $\chi=\prod_{c\in B}F_c^2$. Since $F_c^2=Q_c$, $\chi=1$ forces all slow neighbors of $B$ down. For each assignment $\sigma_c=\pm1$ to $B\setminus\{a\}$ define

$$
C_\sigma=Q_a |+\rangle_a\langle-|\prod_{c\in B\setminus\{a\}}
\frac{F_c^2+\sigma_c F_c}{2},
\qquad
|\pm\rangle=(|\uparrow\rangle\pm|\downarrow\rangle)/\sqrt2 .
$$

All $D_j$ commute with $\chi$. Each summand that acts on spin $a$ has all its fast sites in the radius-$2q$ neighborhood and every slow site in its support is forced down on $\chi$. Indeed a slow spectator is within two steps of a center and has at least one fast neighbor. Restricted to $\chi$, the summand is diagonal in the free fast $X$ signs by the individual commutations. Summands not acting on spin $a$ commute with $C_\sigma$ since they commute with all its projectors. Thus exactly for the polynomial normal form,

$$
[\mathcal T H,C_\sigma]=\Delta_{a,\sigma} C_\sigma
\pmod{\epsilon^{q+1}},\quad
\Delta_{a,\sigma}=2m_a+\sum_{j=2}^q\epsilon^j\Delta^{(j)}_{a,\sigma}.
$$

Only fast signs within $2q$ can affect the gap. All odd corrections vanish. Each odd-order monomial is odd under the parity of the slow excitation number, since $V$ is odd and $H_0,W$ are even. Its restriction on the locally clean support is zero.

Take the degree-$q$ polynomial $\widetilde C_\sigma=\mathcal T^{-1} C_\sigma$ truncated at $q$. It differs in norm by $O(\epsilon)$ from $C_\sigma$. In the exact commutator $[H,\widetilde C_\sigma]-\Delta_{a,\sigma}\widetilde C_\sigma$ all coefficients through degree $q$ vanish. The remaining coefficients are bounded local operators by the connected-support argument, so the norm is $O(\epsilon^{q+1})$. Integrating the Heisenberg equation after removing the phase gives

$$
\|C_\sigma(t)-e^{it\Delta_{a,\sigma}}C_\sigma\|
\le C_q(\epsilon+\epsilon^{q+1}|t|).
\tag{1}
$$

The same proof with zero gap holds for $\chi$. In an initially clean preparation (all slow sites down), the expectation of $1-\chi(t)$ is therefore of this error order. Since $n_a$ commutes with $\chi$ and

$$
\chi n_a=\tfrac12\chi+\tfrac12\sum_\sigma(C_\sigma+C_\sigma^\dagger),
$$

the clean local prediction controls the physical density at arbitrary times. The finite number of patterns is absorbed in $C_q$. Equation (1) also survives additional constraint-preserving local terms with summed norm meeting any site bounded by a fixed multiple of $\epsilon^{q+1}$, by commuting them directly with the dressed observables.

### Consecutive cycles on one periodic subset

Excite the fast sites carrying label zero and put every other fast site in $|+\rangle$. The slow sites are empty. No second label-zero site enters the gap. Periodicity gives a common gap $\Delta_*$ on these sites, computed with all other contributing signs positive. In (1), summing over any more distant signs gives

$$
\langle n_a(t)\rangle=\cos^2(\Delta_* t/2)+O_q(\epsilon+\epsilon^{q+1}|t|).
$$

The other fast sites have density $1/2$ to the same accuracy since their initial off-diagonal expectations vanish. The fast-sublattice mean thus has peak-to-trough contrast $1/T^2$ up to the error, and the selected subset has contrast one. Take the prefactor of the time window small relative to the desired contrast.

### Full-sublattice returns

Instead excite every fast site. Each density equals, up to the same error,

$$
\tfrac12+\tfrac12\mathbb E_\sigma\cos(\Delta_{a,\sigma} t)
$$

with independent fair signs. Let $M$ count all distinct local gaps in one cell, and partition the $M$ circles of phases $nP\Delta$ into $J=32^M$ product boxes. Among integers $0,\ldots,K$, at least $((K+1)^2/J-(K+1))/2$ unordered pairs share a box by Cauchy-Schwarz. Each positive difference occurs at most $K+1$ times. Hence for $K+1\ge2J$ at least $(K+1)/(4J)$ distinct $n\le K$ have every phase within $2\pi/32$ of zero modulo $2\pi$. At $nP+P/2$ each phase is then within $2\pi/32+O_q(\epsilon^2 P)$ of an odd multiple of $\pi$. For sufficiently small $\epsilon$ and $KP+P/2\le c_q\epsilon^{-(q+1)}$ the corresponding densities all exceed $7/8$ and then fall below $1/8$. The fraction bound is deliberately conservative and can be extremely small. It controls a long prefix, without a bound on the longest gap.

## The second-order distinction

In the clean sector with fast signs $x_a$, the order-two diagonal function is

$$
D_2(x)=\sum_a d_a x_a+
\sum_{b\notin A}
\frac{2^{-|A_b|}}{\sum_{a\in A_b}m_a x_a},\qquad A_b=A\cap N(b).
\tag{2}
$$

A slow flip from the clean sector blocks its adjacent free fast sites. Its squared matrix element is $2^{-|A_b|}$ and the energy lost is the signed denominator. To return, the same slow site must flip again. Equivalently the diagonal part of $\tfrac12[S_1,V]$ gives this sum, since the resonant part of $V$ has no clean-sector matrix elements. No nondegeneracy of the full spectrum is used.

**Kagome.** Every denominator contains two signs. The identity

$$
\frac1{4(mx+ny)}=\frac{mx-ny}{4(m^2-n^2)}
$$

makes (2) linear. Choose $d_a$ to cancel the total coefficient of $x_a$ from its incident stars. With $q=3$ all clean gaps equal $2m_a$ through cubic order. Equation (1) then gives consecutive synchronized full-sublattice returns out to $c\epsilon^{-4}$.

**Triangular.** Each denominator contains three signs. For positive frequencies $a,b,c$ the coefficient of $xyz$ in $1/[8(ax+by+cz)]$ is

$$
\frac{abc}{4((a+b)^2-c^2)((a-b)^2-c^2)},
$$

by summing against $xyz$ over the eight signs. It is nonzero. Every fast triangle has a unique slow center (its centroid). Thus the second-order gap shift $g=\Delta^{(2)}_{a,\sigma}$ contains a nonzero quadratic sign monomial from each incident triangle. A static onsite correction can only change the constant in this gap. Fixing all other signs, at least one of the four assignments of the chosen pair has $g\ne0$.

At the reference cycle nearest $s/\epsilon^2$ with fixed $s>0$, (1) implies that the limiting density loss at a fast site is $\tfrac12\mathbb E[1-\cos(sg)]$. Its Cesàro mean over $s$ is at least $1/8$. Averaging over the finite cell still gives at least $1/8$, so some finite $s$ yields a limiting loss exceeding $1/9$. This proves a real phase-spreading effect on the second-order scale. It does not preclude later returns.

## Context and limitations

[Michailidis et al.](https://arxiv.org/abs/2003.02825) proposed synchronization by adapting drives. [Desaules et al.](https://arxiv.org/abs/2605.05297) studied pinning mechanisms on frustrated arrays. [Qian, #7382](https://github.com/OpenRSI-Foundation/physics-commons/issues/7382) used signed sums on individual fast neighborhoods for a volume-independent $c\epsilon^{-2}$ estimate valid even in dirty backgrounds. [Chen, #7442](https://github.com/OpenRSI-Foundation/physics-commons/issues/7442) found an optimal three-phase leakage bound and finite-cluster revivals with a uniform triangular deformation. Here the larger signed-sum design covers connected processes to fixed order. Dressed conditional coherences give longer clean-state windows and identify a three-body phase shift invisible at first order.

The normal-form method belongs to the prethermalization framework of [Abanin et al.](https://arxiv.org/abs/1509.05386) and [De Roeck and Verreet](https://arxiv.org/abs/1911.01998). See also [emergent symmetries in a staggered PXP chain](https://arxiv.org/abs/2103.09773). Slow variation of one total energy alone would not control these transverse coherences.

The number of labels, field precision and constants can become prohibitive. At $q=3$ the unscaled largest frequency is $3^{15}$, and compressing the fast spread reduces gaps and increases $P$. The limit of small $\epsilon$ is taken after fixing the pattern. All sites have nonzero drives, yet the construction approaches independent fast precession as $\epsilon$ vanishes. This establishes a prethermal density phenomenon. It leaves open uniform drives, weak modulation of all sites, global many-body fidelity, an atypical eigenstate tower and infinite-time stability. Fixed-time local expectations have the usual thermodynamic limit by finite-range locality, and all error bounds survive that limit.

## Reproduction

Run `python -B -I -X utf8 check.py` with Python 3.10 or later. The [standard-library script](check.py) checks periodic separations, overlapping slow stars in both geometries and a synthetic degenerate variant. It performs rational commutator elimination through cubic order using unnormalized $X$ eigenvectors and checks (2) and the sign coefficients. It does not simulate the long-time large array. See [output](check_output.txt) and [research log](log.md).
