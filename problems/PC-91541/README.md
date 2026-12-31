# One growing patch of charge insertions suffices for a vanishing Hall pump

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-91541](https://openrsi.foundation/openrsi-physics/commons/p/PC-091541/). Related discussions include [#5251](https://github.com/OpenRSI-Foundation/physics-commons/issues/5251) · [#15588](https://github.com/OpenRSI-Foundation/physics-commons/issues/15588) · [#16335](https://github.com/OpenRSI-Foundation/physics-commons/issues/16335).

**Partial result for interacting models.** I prove that the charge criterion of [Qian, #15588, §§2–4](https://github.com/QingyunQian/OpenProblemHunter/blob/3527f6871731ce2d377f699ceb2e0c9717dbd003/problems/mathematical-physics/PC-091541-virtual-charges-hall-pump/submission/solution.md) needs to hold only in **one growing square anywhere on the torus**, and it may have a controlled error there. In particular an injective spin PEPS may have arbitrarily ill-conditioned tensors everywhere except one such square. No tensor description outside the square is needed for the general criterion.

I use the [charge pump of Zhang, Levin and Bachmann, Fig. 2 and (8)–(11)](https://arxiv.org/pdf/2107.10316) with the assumptions of [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5251), in particular the normalized ground trace and **no** local topological order hypothesis. I use Qian's bilinear ground-space covariance and the crossing geometry of [#16335, §§3–4](https://github.com/gitchw/physics-commons-contributions/blob/53bb6289c1a98925987d9c529f040e0db96c6b67/pc91541/proof.md). The new local step uses frustration freeness to identify a restricted insertion on the ground space with a filtered seam up to endpoint corrections. Moving the crossing requires no translation symmetry and no gap at nonzero twists.

## Statement

Let $H=\sum_j\Phi_j$ be as on the card, with $\Phi_j P=0$ for the full ground projection $P$, uniform gap $g>0$, charge conservation term by term and uniform locality and norm bounds. Use bounded-diameter cells with charges $q_x$ given by the sums of site charges, and reference points in each cell. Distances below are in the original lattice. Operators are even in a fermionic model. Write
$$
 \omega(X)=\mathrm{Tr}(PX)/\mathrm{Tr}P,\quad
 C(X,Y)=\omega(X(1-P)Y).
$$

Suppose a square of half-side $4R$ is available, $R\to\infty$, $R\le L/100$, with the following properties. Within that square take a bounded-degree oriented graph on cells, of bounded bond lengths, with positive incidence at each tail and negative at the head. For each bond use an operator $J_e$ supported within a fixed distance of it. Require
$$
 \|J_e\|\le C_0 R^k,\quad [J_e,J_f]=0,\quad [J_e,q_x]=0,\qquad
 \left\|(1-P)\left(q_x-\sum_e\epsilon_{xe}J_e\right)P\right\|\le\delta
 \tag{1}
$$
for a fixed $k\ge0$. The commutations apply to all included bonds and all cells, and the last condition need hold only in the concentric square of half-side $3R$. Neither Hermiticity nor commutation with adjoints of the insertions is assumed.

Then for every fixed positive $m$,
$$
 |\nu_L|\le C_m R^{-m}+ C R^{k+2}\delta . \tag{2}
$$
For example one can take $R=\lfloor\log L\rfloor$ and exact identities there. The conclusion in that case is convergence, with no claim of superpolynomial decay in $L$. The patch can move with $L$ and have vanishing area fraction.

## Local estimates and changing the crossing

For a bounded local operator $X$ use a fixed quasi-adiabatic filter $\mathcal I$ multiplying an entry of energy difference $\lambda$ by $1/(i\lambda)$ for $|\lambda|\ge g$, continued smoothly and oddly inside the gap and zero at zero. Equivalently integrate its Heisenberg evolution against a real time kernel with rapidly decreasing tails. This filter has bounded norm. Its time kernel is integrable since one can split off the odd high-frequency $1/\lambda$ tail with bounded sine integral near time zero and integrate by parts arbitrarily often at large time. Filtered local terms admit ball truncations to radius $r$ with errors $O((1+r)^{-m})$ for all $m$ by the finite-range [Lieb–Robinson estimate](https://arxiv.org/abs/math-ph/0506030). Restrict the evolution to that ball up to time proportional to $r$ with sufficiently small proportionality and use the time tail thereafter. Uniform bounds scale linearly in the initial operator norm.

For local terms $X,Y$, possibly filtered this way, both $C(X,Y)$ and $\omega([X,Y])$ decay faster than any power of the separation of their centres, times the original norm bounds. For the covariance this is the ground-space projected estimate of #15588 §2. In brief, filter $Y$ with a smooth positive-frequency switch, zero through $g/3$ and one above $2g/3$. This gives $Y_+ P=(1-P)YP$ and $PY_+=0$, hence $C(X,Y)=\omega([X,Y_+])$. For disjoint unfiltered supports the $1/t$ singularity in time is compensated by the short-time commutator bound proportional to $e^{v|t|}-1$, and the tails decay faster than powers by the smooth switch derivative. For already filtered operators first truncate at one quarter of the distance. The resulting polynomial support factors are harmless. All uses below concern polynomial sums or summable tails. Also
$$
 C(X,Y)-C(Y,X)=\omega([X,Y])
$$
by cyclicity in the normalized trace.

For a real periodic scalar profile $h$ on sites put $Q_h=\sum h_i q_i^{\rm site}$. The filtered current
$$
 K_h=\sum_j \mathcal I(i[\Phi_j,Q_h])
$$
is Hermitian with $[K_h-Q_h,P]=0$. We also use **seams** $s$, namely integer step profiles on the cover with fixed additive increments along the two periods. Each current summand uses only the local lift on the support of $\Phi_j$. The choice of lift is immaterial by charge conservation. We use bounded jumps and only boundedly many steps locally. Such a seam need not define a charge operator on the torus. For every site $i$ we nevertheless have
$$
 \omega([q_i^{\rm site},K_s])=O(L^{-\infty}) . \tag{3}
$$
Indeed replace the seam by a bounded periodic profile agreeing with its lift in the ball of radius $L/8$ about $i$, subtracting a constant there if necessary. All our seams have bounded oscillation in such a ball. Only distant current terms change, and the periodic result is zero by $[K_h-Q_h,P]=0$ and commuting site charges.

Consequently $\omega([K_s,K_t])$ is unchanged up to $O(L^{-\infty})$ by replacing either seam with one of the same increments and bounded periodic difference. For the difference $h$ replace $K_h$ by $Q_h$ in the expected commutator, and apply (3). This also allows rounding step profiles to cells by taking their values at the reference points on nearby lifts.

To see the connection with the disk convention, first replace $Q_B$ in the pump commutator with $K_B$, then discard its upper half by separation from $K_A^-$, as in #15588. Thus $i\nu_L=\omega([K_A^-,K_B^-])+O(L^{-\infty})$. The split of the filtered current uses term centres. Fixed fractional truncations as in the disk prescription change this only by superpolynomial errors. Use two seams agreeing locally with the disk indicators up to constants at the lower crossing, with no other mutual crossing. For clarity, the construction of #16335 §3 in coordinates scaled by $L$ takes
$$
 p=(0,-\sqrt3/8),\quad
 u(y)=-1/8+\sqrt{1/16-y^2},\qquad
 v(x)=-\sqrt{1/16-(x-1/8)^2}
$$
near $p$ and the two step profiles $-\lceil x-u(y)\rceil,\ \lfloor y-v(x)\rfloor$. Match the boundary tie conventions. Extend the arguments periodically by clipping the signed displacement from the reference coordinate to $\pm 1/200$, returning it linearly to zero at three times that distance, then keeping it zero. The second graph stays within $0.7/200$ vertically of $p$ and its displacement has sign opposite to that of $x$ or is zero. The first graph is increasing there, giving only the crossing at $p$. The two seam currents have exactly the same commutator expectation up to $O(L^{-\infty})$: all pairs with centres outside a fixed small crossing neighbourhood on at least one curve are macroscopically separated, and the remaining local inputs coincide with those of the lower semicircles. Opposite upper and lower semicircles of different disks are also macroscopically separated. This uses only locality, not the free-fermion assumptions elsewhere in #16335.

By (3) we may now use straight vertical and horizontal seams crossing at the given patch centre, rounded to cells, with the same respective increments $(-1,0),(0,1)$. Write $s,t$ for these profiles. We have
$$
 i\nu_L=C(K_s,K_t)-C(K_t,K_s)+O(L^{-\infty}). \tag{4}
$$

## Open segments and endpoint errors

Set the new crossing to the coordinate origin. In the vertical seam sum retain centres at heights $|y|\le R$, calling this sum $U_s$. Construct $Y_s$ by summing $(s_{\rm tail}-s_{\rm head})J_e$ over patch bonds whose midpoints have $|y|\le R$. Only bonds straddling the seam enter. Make the corresponding horizontal definitions $U_t,Y_t$ by exchanging the axes. The $Y$ operators have norm $O(R^{k+1})$ and commute with each other and the cell charges.

The key consequence of frustration freeness is
$$
 (1-P)Y_sP=(1-P)(U_s+B_s)P+E_s,\qquad
 \|E_s\|\le C R\delta , \tag{5}
$$
where $B_s$ is a bounded number of filtered local terms near the two endpoints $(0,\pm R)$ with original norms $O(R^k)$. The same estimate holds horizontally. Here is a direct proof.

For a term $\Phi_j$ within a fixed range of the open segment but sufficiently far from its endpoints, take all cells $x$ in a fixed large ball about $j$. Choose its radius such that every $J_e$ meeting $\Phi_j$ has both ends inside the ball. Multiply (1) by the **local** bounded values $s_x$ and sum over these cells. Acting by $\Phi_j$ from the left kills every ground component. All $q_x$ and $J_e$ with disjoint supports disappear too, since they commute past $\Phi_j$ and $\Phi_j P=0$. Every relevant insertion thus occurs with its complete coefficient $s_{\rm tail}-s_{\rm head}$. This proves
$$
 \Phi_j Y_sP=[\Phi_j,Q_s^{\rm loc}]P+O(\delta)
$$
for the local lift. One can include a fixed-width strip containing the supports of all possible nonzero terms on either side. Outside the strip both sides vanish, using the segment truncation for the current side. The only exceptions are within fixed distance of either endpoint. There the difference on $P$ equals a local operator times $P$ of norm $O(R^k)$ before restriction: retain only bonds overlapping the term in $\Phi_jY_s$, and subtract the included local current commutator if present.

Sum the identities to express $H Y_sP$. Apply the reduced inverse of $H$ on $1-P$, bounded by $1/g$. On any local input $X P$ this operation gives $(1-P)\mathcal I(iX)P$ by the spectral multiplier. This proves (5). In particular an endpoint error need not be small in norm. Its contribution at the other seam is small by distance.

## Covariance at one crossing

Write $\doteq$ for equality up to the right side of (2), allowing arbitrary $m$. We have
$$
 C(K_s,K_t)\doteq C(U_s,U_t)
 \doteq C(U_s,Y_t)\doteq C(K_s,Y_t).
$$
For the first and last steps, summing the two transverse strings uses a distance bounded below, up to constants, by the sum of their coordinates away from the crossing. Tails beyond $R$ are thus $O(R^{-\infty})$, even for $R$ growing arbitrarily slowly compared with $L$. In the middle step (5) acts only on the right ground vectors. The endpoint terms are at distance at least $R-O(1)$ from the vertical string. The norm error costs at most $O(R^2\delta)$.

Choose a bounded periodic profile $h$ equal to $s$ on a square of half-side $2R$ about the crossing and zero outside a square of half-side $3R$, constant on cells. Locality gives
$$
 C(K_s,Y_t)\doteq C(K_h,Y_t)
 =C(Q_h,Y_t)=C(Y_t,Q_h)=C(Y_t,K_h)
 \doteq C(Y_t,K_s).
$$
Each omitted summand is far from the entire support of $Y_t$. Summing by distance on the two-dimensional lattice costs only polynomial factors in the tail bound, including for the remote parts of $K_s$. The middle swap is exact because the cell charges commute with $Y_t$. Next
$$
 C(Y_t,K_s)\doteq C(Y_t,U_s)\doteq C(Y_t,Y_s)
$$
by the same separation and (5). This last norm error is $O(R^{k+2}\delta)$. No norm error was multiplied by a full string of length $L$. Exchanging $s,t$ gives the other order in (4). The difference is $\omega([Y_t,Y_s])=0$, proving (2). In particular the substitutions used the insertion identity only on the ket, without replacing any insertion by its Hermitian part.

## Consequences

For an injective spin PEPS after bounded blocking with bounded-degree, bounded-length bonds, take a unique ground vector. Apply the exact algebra of #15588 §4, recalled here to specify the conditioning dependence. The reduced support at each cell equals the range of its injective map $V_x$. The other injective maps preserve full Schmidt rank across that cell. Its charge preserves the support by global symmetry. Pulling the total charge equation back to a product of maximally entangled pairs gives a scalar on this product from the sum of $V_x^+q_x V_x$, with $V_x^+$ the left pseudoinverse. After grouping parallel links, expand each matrix into identities and traceless factors on the incident legs. Excitations of two or more pairs in a star arise at a single cell, so vanish by orthogonality and full Schmidt rank. Single-leg matrices at the two ends cancel by negative transpose. The remaining matrices are scalar parts and one traceless matrix $m_e$ per oriented leg. These are bounded by a constant times the local condition number by normalized partial traces. At the tail take $V_x(m_e\otimes I)V_x^+$ extended by zero. These operators commute, commute with cell charges and give (1) exactly on the ground ket. Their norms are at most a constant times the **square** of the tail condition number. The identities apply inside the smaller square after dropping all bonds not contained in the larger one.

Consequently polynomial conditioning in $R$ **only on that patch** suffices. The rest of the injective maps need no quantitative lower singular-value bound. For example $o(L^2)$ exceptional cells with arbitrary conditioning and a common constant bound on all the others suffice. For every fixed patch size a uniformly translated patch then has expected exceptional count tending to zero, so the maximum available good size tends to infinity. The same reasoning with (1) does not require an injective description at all if the local identities are otherwise available. In the opposite direction a family with pump uniformly away from zero must avoid growing patches of these types.

This does not prove the assertion for arbitrary disordered free fermions or all injective tensors with uncontrolled conditioning throughout the lattice. It also gives no thermal conclusion.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [program](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). Only the specified steps are tested.
