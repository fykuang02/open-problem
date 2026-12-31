# A time-integrable reservoir perturbation test for return at finite interaction and compact bandwidth

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-4280](https://openrsi.foundation/openrsi-physics/commons/p/PC-004280/). Related threads include [#3093](https://github.com/OpenRSI-Foundation/physics-commons/issues/3093) · [#5671](https://github.com/OpenRSI-Foundation/physics-commons/issues/5671).

## Test

Consider the symmetric two-spin impurity in [#5671, §§1–5](https://github.com/DTitovAI/physics-commons-research/blob/30590404bab8b50f1823926741db22017d639f84/pc-4280-impurity-equilibrium/proof.md) with real hopping $g$, $H_d=U(n_\uparrow-1/2)(n_\downarrow-1/2)$, chemical potential zero and independent identical continuum channels. Take that paper's Lorentzian $J_0(e)=1/[\pi(1+e^2)]$ as a comparison spectrum. I assume its strict finite certificate holds and use its auxiliary generator and exponential bound as inputs. In particular its certificate at $g=1$, $U=4$, $\beta=2\arctan(1/4)$ is used without rechecking the matrix computation. [#3093](https://github.com/QingyunQian/OpenProblemHunter/blob/845e1e407e552dc747a1f6f1edb74d6cd29f46e5/problems/PC-004280-fermionic-mean-force-gibbs-equilibration/proof.md) provides the earlier narrow-residual-width and hot wide-band comparison. My change is to permit nonanalytic reservoir correlations and **compact spectral support** via a summable insertion expansion. The dot interaction, hopping and temperature are held fixed.

Write $S(t)$ for the auxiliary evolution in #5671, $P$ for its limiting scalar projection. Use constants $K\ge1,c>0$ with
$$
 \|P\|,\ \|S(t)\|\le K,\qquad \|S(t)-P\|\le K e^{-ct}.
$$
Such constants follow from the strict test. More explicitly if the quotient Lyapunov function has metric bounds $mI,MI$ and derivative at most $-\eta\|z\|^2$, take $c=\eta/(2M)$, $D=\sqrt{M/m}$. For the bounded scalar feed row of norm $B$, the quotient norm is at most $D e^{-ct}$ and the residual scalar feed at most $BD e^{-ct}/c$. Thus $K=2+2D(1+B/c)$ suffices. In the notation of §4 one can use $m,M$ from the direct sum metric, and $\eta$ the smaller of the finite matrix and scalar strict margins. The row norm is bounded by the sum of the bounded generator-term norms since the unbounded number term is diagonal.

Let $J\ge0$ be even and integrable. For $H=J-J_0$ put
$$
 L(t)=4g^2\left(\left|\int H(e)\cos(et)\,de\right|
           +\left|\int H(e)\tanh(\beta e/2)\sin(et)\,de\right|\right).
$$
A sufficient condition for trace-norm return from every even initial dot state and free thermal bath to the **coupled** equilibrium restriction is
$$
              4K^2\|L\|_{L^1(0,\infty)} < c.                     \tag{1}
$$
With a finite positive order $r$ moment of $L$, the error is $O((1+t)^{-r})$. No smallness of that moment is required.

In particular take $J(e)=J_0(e)\phi(e/W)$ with a fixed smooth even cutoff between zero and one, equal to one on $[-1,1]$ and zero outside $[-2,2]$. For both $h=H$ and $h=H\tanh(\beta e/2)$ we have $\|h^{(k)}\|_1=O_{k,\beta,\phi}(W^{-1-k})$ for $W\ge1$ by the product rule. Their transforms are bounded by $\min(\|h\|_1,\|h''\|_1/t^2)$, so each positive-time norm is at most $2\sqrt{\|h\|_1\|h''\|_1}=O(W^{-2})$. Repeating integration by parts gives every moment finite. Hence every sufficiently large **finite** $W$ has faster than any inverse power return in the stated preparation. Width here cuts the tails, while the central peak retains its fixed unit half-width. The sufficient width can be very large.

## Expansion and the ordering estimate

Use the thermal exterior transformation of #5671 §2 for the actual bath. Because of evenness, its two kinds of forward contractions are diagonal in the four real directions and differ from the comparison ones by the two transforms in $L$ (up to phases). Expand each contracted line as comparison plus difference. Mark the latter lines. For a history of $k$ marked pairs, between successive marked vertices propagate by $S$ on the dot and comparison auxiliaries, initially with auxiliary vacuum. At the end take the comparison vacuum coefficient. The earlier end of a pair inserts dot exterior annihilation $b_j$ and the later end inserts $b_j^*$ or $b_j$, all of norm at most one. The sum of absolute pair coefficients at fixed delay $d$ is bounded by $L(d)$. Signs can depend on the marked matching.

For precision, select the marked contractions in an ordered Wick word. Move their bath symbols past the remaining vertices in their original order. A whole unmarked hopping vertex is even, so this leaves only signs from the marked symbols and their matching. Dot evolution is also even. The surviving comparison symbols, including any unmarked line spanning a marked vertex, now have the same vacuum contraction rule as in §3 of #5671 with odd dot insertions. Thus the propagators between insertions act on the **full** comparison exterior space. No vacuum reset occurs at a marked time. At a fixed finite horizon regrouping is legitimate. For $2l$ vertices there are at most $(2l-1)!!$ pairings, each bounded by a constant to the power $2l$ including choices of labels and dot factors, against simplex volume $t^{2l}/(2l)!$. This gives a convergent majorant before using decay.

A start of a marked line annihilates $P$ because $b_j$ kills the joint scalar. Each start therefore earns $K e^{-cs}$ for the gap $s$ from the **immediately preceding event**, measured from time zero for the first. Each end costs at most $K$ for its preceding gap. Crucially, when integrating we sum over start/end patterns **without paying a matching factorial**.

Indeed, fix a binary pattern and label pairs by order of start. Give each label one nonnegative preceding start gap $s_i$ and a delay $d_i$. At a start advance the clock by $s_i$ and schedule the return $d_i$ later, rejecting if an earlier scheduled return is skipped. At an end take the earliest pending return or reject if none. Ties have measure zero. Thus the pattern and these variables determine the matching and times. On each matching cell the change of variables has unit absolute Jacobian, since in event order each new event time is an earlier time plus its own new gap or delay. The cells are disjoint. Dropping the restrictions after this change costs no multiplicity. There are at most $4^k$ patterns. The last event time $r_k$ is at most $\sum_i(s_i+d_i)$ since each end gap is bounded by its own delay.

With $r_0=0$ for the empty history, the final propagator is $S(t-r_k)$ on $r_k\le t$. Hence the integrated norm at order $k$ is at most
$$
               K \left(4K^2\|L\|_1/c\right)^k .
$$
Dominated convergence gives a scalar limit $c_O I$ for the free bath average of each dot observable $O$. To bound the error, on $\sum_i(s_i+d_i)\le t/2$ use the exponential remainder in the last propagator. On the complement, including histories omitted at time $t$, use the $r$th moment under the product weights. For $\|L\|_1>0$ the normalized moment is at most $C_r(1+k)^{\max(1,r)}$ by the elementary power sum inequality. The geometric margin absorbs this polynomial. The case $L=0$ follows directly.

## Identifying the scalar

Use the normality and external insertion argument of #5671 §5, based on the bounded KMS perturbation theorem as used in [Cornean, Moldoveanu and Pillet](https://arxiv.org/abs/1305.4410). The interaction is bounded because $J$ is integrable. Test the evolved dot observable between finite field-polynomial vectors in the reference GNS space of tracial dot and free thermal reservoir. After thermal Wick ordering there are at most the external degree many outgoing legs paired with external fields. Each such vertex at time $v$ inserts another $b_j$ and an overlap of a bounded linear functional with the freely rotated $\sqrt J\,{\bf e}_j$ at time $t-v$. The overlap is uniformly bounded and vanishes for fixed $v$ as $t\to\infty$ by Riemann–Lebesgue, since products of two square-integrable functions are integrable. This statement uses the actual reservoir even for compact spectral support.

For fixed positive number $p$ of external legs the same ordering proof uses $p$ additional starts with preceding gaps and no scheduled returns. The patterns cost at most $4^k\binom{2k+p}{p}$ times a constant depending on the external data. The extra gaps integrate for a factor $(K/c)^p$, so (1) still permits dominated convergence. At fixed variables all event times are fixed, so each such contribution vanishes. The term without external legs gives $c_O$ times the reference vector pairing. Density and the uniform physical observable norm imply weak operator convergence to the scalar. Normality and invariance of coupled KMS identify it as the equilibrium expectation. Finite dot dimension gives the stated trace-norm conclusion.

The test is sufficient only. In particular it cannot hold if an uncoupled conserved dot occupation retains memory. It does not treat arbitrary band edges or establish mixing at low temperature outside the certified neighborhood.

## Reproduction

Run `python -B -X utf8 check.py` in this directory with the Python 3 standard library. See the [check](check.py), [output](check_output.txt) and [research summary](log.md). The finite examples test selected identities only.
