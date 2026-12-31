# Aspect-independent relaxation with intermittent and ordered triangular dimer flips

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91631](https://openrsi.foundation/openrsi-physics/commons/p/PC-091631/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and verification. Research note for expert review.

For [the triangular dimer model](https://github.com/OpenRSI-Foundation/physics-commons/issues/15881) I use the aspect-independent static gap of [Titov, #16104](https://github.com/OpenRSI-Foundation/physics-commons/issues/16104) or the alternative derivation in [#16129](https://github.com/OpenRSI-Foundation/physics-commons/issues/16129), with the local inputs cited there. Write $\gamma>0$ for that uniform lower bound on the positive spectrum. All statements below are for the same sufficiently large short side and even total area. I allow **every instantaneous generator to be disconnected**, even to update just one lozenge at a time.

For lozenge $i$, write $T_i$ for flipping when possible and acting as the identity otherwise. Let $P_i=(I-T_i)/2$, a projection. Then $H=2\sum_iP_i$ in the question's normalization, since distinct flips have distinct symmetric differences. Use the Hilbert space of complex functions on coverings with counting measure, and let $\Pi$ be the orthogonal projection onto functions constant on each flip component, including all isolated vertices.

## Ordered updates

In a sweep use an arbitrary finite sequence of maps
$G_j=I-\alpha_j P_{i_j}$ with $0<\alpha_j\le1$. These update by a flip with probability $\alpha_j/2$ when allowed. The sequence and its repetition counts need not be uniform. Suppose
$$
 0<\ell\le \sum_{j:i_j=i}\alpha_j\le U<\infty
$$
for each lozenge. With $C=\ell^{-1/2}+44\sqrt U$ the product $S=G_m\cdots G_1$ satisfies
$$
 \|(S-\Pi)f\|^2\le \frac{2 C^2}{2 C^2+\gamma}\|(I-\Pi)f\|^2 .
\tag{1}
$$
This is a singular-value estimate even for nonsymmetric sweeps. The number of visits to a lozenge can diverge if each visit is sufficiently weak. An ordinary ordered heat-bath sweep uses $\ell=U=1$.

This extends a method of the [detectability lemma](https://arxiv.org/abs/1602.01210) to repeated partial updates under summed exposure control. Subtract $\Pi f$ throughout and write $\psi_j=G_j\psi_{j-1}$. Every step fixes the entire kernel and preserves its orthogonal complement. Define
$$
 E_i=\sum_{j:i_j=i}\alpha_j\|P_i\psi_{j-1}\|^2.
$$
The norm loss at step $j$ is $\alpha_j(2-\alpha_j)\|P_{i_j}\psi_{j-1}\|^2$, hence $\sum_iE_i\le\|\psi_0\|^2-\|\psi_m\|^2$.

For a fixed $i$, choose a visit with pre-update projected norm at most $\sqrt{E_i/\ell}$ by weighted averaging. Commuting updates including this visit cannot increase the norm of the $P_i$ projection. For another lozenge $k$ meeting $i$ at a vertex the possible increase at a visit is at most $\alpha_j\|P_k\psi_{j-1}\|$. Disjoint lozenges commute. Cauchy–Schwarz over visits to $k$ bounds the accumulated increase by $\sqrt{U E_k}$. Therefore
$$
 \|P_i\psi_m\|\le \sqrt{E_i/\ell}+\sqrt U\sum_{k\sim i}\sqrt{E_k}
$$
where $\sim$ denotes distinct lozenges sharing a vertex. Each site belongs to at most 12 lozenges (three orientations, four positions), so the symmetric adjacency matrix has norm at most $4(12-1)=44$. Taking the Euclidean norm over $i$ gives $\sum_i\|P_i\psi_m\|^2\le C^2\sum_i E_i$. Apply the static spectral gap at the final vector to obtain (1).

## Simultaneous time-dependent rates

For integrable nonnegative $h_i(t)$ on an interval $[0,T]$ let
$\dot\psi=-\sum_i h_i(t)P_i\psi$, so actual flip rates are $h_i(t)/2$. Assume $\int_0^T h_i\in[\ell,U]$ for every $i$. Then
$$
 \|\psi(T)-\Pi\psi(0)\|^2
 \le\frac{C^2}{C^2+\gamma}\|\psi(0)-\Pi\psi(0)\|^2 .
\tag{2}
$$
Indeed now $E_i=\int h_i\|P_i\psi\|^2$ and the squared norm loss is $2\sum_i E_i$. Choose a time of projected norm at most $\sqrt{E_i/\ell}$. For subsequent times the projected equation has dissipative homogeneous part from all lozenges commuting with $P_i$, including $i$, and forcing from the rest of norm at most $\sum_{k\sim i} h_k\|P_k\psi\|$. Variation of constants and contraction of the homogeneous evolution give the same estimate on the final projection. This proves (2) without controlling the maximum instantaneous rates.

Successive intervals or sweeps with the stated uniform exposures contract geometrically, even if the schedule changes. The contraction is per completed interval, with no uniform bound in elapsed time if the intervals themselves become unbounded. The argument does not imply total-variation mixing from every point in a constant number of sweeps, and does not permit arbitrary configuration-dependent rates.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3.11 or later. Only the standard library is needed. The finite checks supplement the argument and do not verify the general theorem or external inputs.
