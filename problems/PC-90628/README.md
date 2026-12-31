# Exponential spin-ice counts at prescribed momentum beyond a logarithmic window

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90628](https://openrsi.foundation/openrsi-physics/commons/p/PC-090628/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, comparison, writing and verification. Partial result for expert review.

Let $N=4n$ be the spin count and $G$ the group of $n$ primitive translations. For sufficiently small $\lambda>0$, all sufficiently large even periods, every minimizing total-magnetization sector, **every** character of $G$, and integers $1\le m\le cN$, the count with multiplicity in that sector and character in
$$
 (E_0,E_0+C J_{zz}\lambda^3(m+\log^2 N)]
$$
is at least $\exp[c m\log(N/m)]$. Constants are absolute. In particular the unrestricted count scale survives momentum restriction for $m\ge\log^2 N$. The first gap at fixed coupling remains open.

For the full model of [#5024](https://github.com/OpenRSI-Foundation/physics-commons/issues/5024) see [#5700](https://github.com/OpenRSI-Foundation/physics-commons/issues/5700) for extensive counting, [#5896](https://github.com/OpenRSI-Foundation/physics-commons/issues/5896) for unrestricted multi-excitation counting and [#13223](https://github.com/OpenRSI-Foundation/physics-commons/issues/13223) for linear counts at each momentum in a constant cubic window. The new step is a smooth localization to disjoint translates before the entropy construction. The extra logarithmic cost makes the result complementary to the constant-window bound.

## Inputs and a comparison for diagonal tests

Use the real, symmetry-preserving dressing of [the counting proof, §§2–3](https://github.com/JD-AI-Research-Labs/physics-commons-pc90628/blob/e50911a5772ed6d0191f770153054324fd4e2837/proof.md) in units $J_{zz}=1$. We use that expansion as a lemma. In a minimizing sector its normalized real invariant ground vector $\Omega$ has
$\sum_h\langle X_h\rangle\ge N/72$ over the $N$ alternating hexagon flips, and defect probability $O(\lambda^3)$ at every tetrahedron. Write $s\in\{\pm1\}^N$ and $T$ for the dressed Hamiltonian. If a complex diagonal multiplier $D$ has single-coordinate oscillations bounded by $l_i$, then
$$
 \langle D\Omega,(T-E)D\Omega\rangle\le C\lambda^3\sum_i l_i^2. \tag{1}
$$
Indeed symmetrization gives the sum with weights $-T_{su}\Omega_s\Omega_u/2$ of $|D(s)-D(u)|^2$. On a support $Y$ the last factor is at most $|Y|\sum_{i\in Y}l_i^2$. Ring terms have bounded incidence at order three. The bounded-range residual $F$ through order three in §2 has absolute row sum for entries changing spin $i$ at most $C\lambda$ times the nearby defect count (apply its localized conjugation estimate to $Z_i$). Each change has bounded size. Use $2|\Omega_s\Omega_u|\le\Omega_s^2+\Omega_u^2$ and the defect estimate. For the series remainder the row norm costs at most $2^{|Y|/2}$ times operator norm. The incidence series in §2 stays summable with this extra factor and $|Y|$, since $|Y|\le C(k+1)$ at depth $k$, shrinking the absolute coupling range if needed. It still starts at fourth order.

## Excluding almost periodic strings in the flip sum

Write $d_g(s)$ for the Hamming distance from $s$ to $gs$, $g\ne1$. For each fixed sufficiently small $\delta>0$,
$$
 \sum_{s:\min d_g(s)\le\delta N}\sum_{h\ {\rm flippable}}|\Omega_s\Omega_{h s}|
 \le C\sqrt\delta\,N
$$
for large $N$, where $hs$ is the flipped configuration. To see this, use probabilities $p_g(s)$ proportional to $\exp[-d_g(s)]$. A flip changes each distance by at most twelve so $p_g(s)\le e^{24}p_g(hs)$. On the indicated rows $\sum_g p_g d_g\le\delta N+\log n$ by the entropy identity.

For fixed $g$ each mismatched coordinate belongs to at most six rings. At most $6d_g(s)$ rings hit such coordinates. For every other flippable ring, at least one coordinate in it has its partner under $g^{-1}$ outside, hence after the flip it is mismatched. Indeed no nonidentity translation preserves a single elementary hexagon for large periods, by the bounded diameter of a lift. Split the weighted sum with weights $p_g(s)$ accordingly. For the first part Cauchy–Schwarz on $(s,g,h)$ bounds the two squared factors by $6(\delta N+\log n)$ and $e^{24}N$. For the second the factors are bounded by $N$ and $6e^{24}(\delta N+12+\log n)$ by reversing flips and retaining only rows of minimum distance at most $\delta N+12$. This proves the estimate.

## A disjoint packet

Take independent standard Gaussian coordinates $a_i$. Score each translate by $Y_g(s)=a\cdot(gs)/\sqrt N$. Put
$$
 f_g(s)=\min(1,[Y_g(s)-\max_{h\ne g}Y_h(s)]_+/b),\qquad
 b=\eta/\sqrt{\log N}.
$$
Only one function can be positive. For every far row ($\min d_g>\delta N$), the probability of a gap at least $b$ can be made at least $1-\epsilon$ by taking $\eta$ sufficiently small at fixed $\delta,\epsilon$, uniformly for large $N$. Indeed, conditional on Gaussian coordinates orthogonal to the unit vector for $Y_g$, winning means $Y_g>u$ for some threshold, since all relative slopes are at least $2\delta$. Shifting the winning coordinate upwards by $b/(2\delta)$ gives gap at least $b$. Restricted to $Y_g\le3\sqrt{\log N}$ this shift retains at least $\exp[-3\eta/(2\delta)-b^2/(8\delta^2)]$ of its Gaussian mass. Sum over the disjoint winners, losing at most $nN^{-9/2}$ in the cutoff.

On the event $\max_i|a_i|\le3\sqrt{\log N}$, of probability $1-o(1)$, each $f_g$ has single-spin oscillations at most $K=C_\eta\log N/\sqrt N$. Across a ring flip the scalar product of the two vectors of weights is in $[0,1]$ and is at least $1-6K$ if the first row has gap at least $b$. Consequently there is a realization on this event with
$$
 \sum_{g,h}\langle f_g\Omega,X_h f_g\Omega\rangle\ge c_0N.
$$
Indeed the loss in expectation against the unlocalized sum is at most $C\sqrt\delta N+(\epsilon+o(1)+6K)N$, using the preceding estimate and $\sum_{s,h}|\Omega_s\Omega_{hs}|\le N$ on legal flips. Choose $\delta$ then $\epsilon$ small. No positivity of the dressed vector is needed.

By translation symmetry $w=n\|f_1\Omega\|^2\in[c_0,1]$, and $\phi=f_1\Omega/\|f_1\Omega\|$ has summed flip expectation at least $c_0N$. Its diagonal descendants have supports disjoint from their nonidentity translates. Thus the map
$$
 J_\chi u=n^{-1/2}\sum_g\overline{\chi(g)}\,g u
$$
is an isometry on vectors supported on $f_1>0$ into character $\chi$. For any set $A$ of $m$ spins the vector $J_\chi Z_A\phi$ is a diagonal multiplier of $\Omega$ whose value is
$w^{-1/2}\sum_g\overline{\chi(g)}f_{g^{-1}}(s)Z_{gA}(s)$.
For each bit change, the change in the weights costs at most $2K$ in absolute sum. The remaining sign-change term for coordinate $i$ is bounded by twice the weight of the active translate if $i\in gA$. Here the active translate depends on the row, so taking coordinatewise suprema for the latter term would lose the bound.

Instead, in the symmetrized proof of (1) split the squared difference by the two endpoints. Weight changes cost $C K^2 |Y|^2$ on support $Y$. Sign changes cost at most
$C\sum_g f_{g^{-1}}(s)^2 {\bf1}_{Y\cap gA\ne\emptyset}$
using the first endpoint. To avoid a defect estimate conditioned on the winner, **average over the choices of $A$** as follows.

## Counting

Choose $r\ge c_1N$ disjoint rings with expectations in $\phi$ at least $v=c_0/2$ by bounded incidence and greedy selection. Mark one spin each. Make $m$ disjoint groups of $q=\lfloor r/m\rfloor$ marks and choose one uniformly and independently per group. For every fixed row, winner and support the hit probability is at most $|Y|/q$. In the residual $F$ use the actual changed bits as $Y$, of bounded size. The same absolute sums as in (1) give **mean** energy excess at most $C\lambda^3(NK^2+N/q)$, as required.

The equal mixture of the $q^m$ projected trials has exactly the entropy of the unprojected mixture by the isometry. For clarity the argument of [#5896](https://github.com/OpenRSI-Foundation/physics-commons/issues/5896) §6 applies to the real vector $\phi$ without translation invariance. Purifying the choices gives register products of normalized sign vectors at each string with probability $|\phi_s|^2$. By strong subadditivity, chain-rule entropy is at least the sum of the register entropies conditioned on the classical signs in earlier groups. Given these signs use the normalized projected vector $\phi'$ and columns $W_i=Z_i\phi'$, $B_i=Z_iX_i\phi'$ in the present group. Then $W^*B$ is diagonal by skew symmetry, with entries at most one averaging to at least $v$ over conditioning since earlier marks miss these rings. The register density is $W^*W/q$. Removing the top $\lfloor vq/2\rfloor$ eigenvectors leaves mean mass at least $v^2/4$ by Frobenius Cauchy–Schwarz on the remaining trace of $W^*B$ and $\|B\|_F\le\sqrt q$. Remaining eigenvalues are at most $2/(vq)$. Thus entropy is at least $\alpha m\log q$ for $\alpha=v^2/8$ and large enough $q$.

Pinch at $E+C'\lambda^3(m+\log^2 N)$ with $C'$ large enough to leave at most mass $\alpha/4$ above. If the lower rank in this character and sector is $D$, entropy is at most $\log 2+\log D+(\alpha/4)m\log q$ since the high block has rank at most $q^m$. Removing at most one ground state and undoing the symmetry-preserving dressing proves the claim after decreasing $c$.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later (standard library). The test checks the orbit convention and group-hit bound only. The thermodynamic estimates and the cited dressing are analytical.
