# A power saving for each fixed number of terminal avalanche waves

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91373](https://openrsi.foundation/openrsi-physics/commons/p/PC-091373/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, analysis, drafting and verification. Partial result for independent review.

## Statement and prior inputs

Use the stationary Abelian sandpile in three dimensions with origin addition as in [#13441](https://github.com/OpenRSI-Foundation/physics-commons/issues/13441). Let $p_k(r)$ be the probability that some wave among the last $k$ reaches sup radius $r$, taking all waves when fewer occur. We show
$$
p_k(r)\le C_k r^{-1-\delta_k}\qquad(k\ge1\text{ fixed})
$$
for positive $\delta_k$. This separates each finite terminal segment from the order $1/r$ expected count of crossing waves ([#14649](https://github.com/OpenRSI-Foundation/physics-commons/issues/14649) §6).

We rely on [#14649](https://github.com/OpenRSI-Foundation/physics-commons/issues/14649), proof.md (6), (7), (11), its wired domination argument in §4, and its last-wave estimate (3). In particular the uniform escape-factor estimate (6) is a substantive prior input. The loop-erasure input (7) there uses [Sapozhnikov and Shiraishi, Lemma 3.2](https://arxiv.org/abs/1512.04864) and interior Harnack. We use its following form. For a walk from $z$ stopped on roots outside Euclidean distance $2L$, except with probability at most $C_J(u/L)^J$, a fresh walk from any site within $u/2$ of $z$ avoids the loop erasure through exiting distance $L$ about $z$ with probability at most $C_J(u/L)^a$, for $1<u<L$. Here $J$ is arbitrary and $a=a_J>0$.

## A crossing with a missing inner site

Fix $1/2<\gamma<1$ and set $s=\lfloor r^\gamma\rfloor$. We prove that the probability of a wave reaching $r$ while missing some site in the sup ball $B_s$ is at most
$$
C_\gamma r^{-1-c(1-\gamma)}
$$
for an absolute $c>0$. Work first on $B_N$, $N\ge 2r$, and use (11) of [#14649](https://github.com/OpenRSI-Foundation/physics-commons/issues/14649), bounding the event by the expected count. It suffices to bound the joint event in the wired two-root forest with origin component red and sink component blue. The normalizing factor in (11) is bounded by transience.

For a fixed $0\ne z\in B_{3s}$, expose its Wilson branch first. If blue, its path $\Gamma$ has the measure of loop erasure of a walk to the sink restricted to not hitting 0 before stopping (restrict the original walk). Given that branch, red radius at least $r$ has probability at most
$$
(C/r) P_0(S[1,\sigma]\cap(\{0\}\cup\Gamma)=\varnothing),
$$
where $\sigma$ is exit from $B_{\lfloor r/16\rfloor}$. Indeed the remaining tree wires the whole branch, and removing branch roots outside $B_{r/8}$ only increases the red connectivity probability by the wired comparison in [#14649](https://github.com/OpenRSI-Foundation/physics-commons/issues/14649) §4. Apply its (6). The escape test stays inside $B_{r/8}$ for large $r$. Drop the original-walk restriction when integrating the nonnegative escape bound. Use the loop-erasure estimate with $J=1$, $u=12s$, $L=r/40$. The origin is within $u/2$ and exiting the Euclidean ball occurs by $\sigma$ for large $r$. The estimate also bounds avoidance for a walk starting at 0 since on the blue event $0\notin\Gamma$. We get
$$
P(z\text{ blue, red reaches }r)\le (C/r)(s/r)^{a_*},\qquad
a_*=\min(1,a_1).
$$

Choose $\epsilon=a_*(1-\gamma)/6$, $m=\lceil r^\epsilon\rceil$, $h=\lfloor s/m\rfloor$. Use all $h\mathbb Z^3$ points with sup norm between $3s/2$ and $5s/2$. The union over these $O(m^3)$ points costs at most $C r^{-1-a_*(1-\gamma)/2}$. It remains to show that having a blue site in $B_s$ while this grid is all red costs $O(r^{-3})$ even without the crossing requirement.

Expose all grid paths first in Wilson's algorithm. Each marginal is loop erasure stopped on either root. Use the loop-erasure estimate with $u=8h$, $L=s/\sqrt m$. The probability any grid path fails the estimate is at most $C_J m^3(8/\sqrt m)^J=O(r^{-3})$ by choosing $J$ sufficiently large. On good all-red grid histories, test each individual site in $B_s$ as the next Wilson start, using the order invariance separately for each marginal. For a blue attachment it must avoid red while reaching sup norm $2s$. Starting there, run $\lfloor s/(16L)\rfloor$ trials up to exit from distance $L$ of the nearest grid point to the current walk position. Each trial moves at most $2L$ including overshoot, so the centers stay in the grid annulus and at distance at most $\sqrt3 h$ from their trial starts. Avoidance has conditional probability at most $1/2$ per trial for large $r$ by the strong Markov property. Thus even summing over $O(r^3)$ starts costs $O(r^{-3})$. This proves the bound with $c=a_*/2$. As in [#14649](https://github.com/OpenRSI-Foundation/physics-commons/issues/14649) §3 it passes to the infinite law by local convergence and almost sure finite stabilization.

## Terminal waves

A wave covering $B_s$ restores all pre-wave heights on $B_{s-1}$, including the unstable height six at 0. Thus another wave follows and reaches $s-1$. In detail, replay the legal prefix through the first hit of that shell. All sites of the prefix have restored heights. Stabilization away from the once-toppled origin has a unique odometer, so that shell must be hit regardless of legal order.

The last-wave estimate in [#14649](https://github.com/OpenRSI-Foundation/physics-commons/issues/14649) gives $\delta_1=\alpha>0$. For $k\ge2$ the missing-site estimate and the replay implication give
$$
p_k(r)\le C_\gamma r^{-1-c(1-\gamma)}+p_{k-1}(s-1).
$$
The last wave cannot cover $B_s$, so it also falls under the first term. Choose $\max(1/2,1/(1+\delta_{k-1}))<\gamma<1$ and take $\delta_k=\min(c(1-\gamma),\gamma(1+\delta_{k-1})-1)$. The expected number of crossings among these waves is at most $k p_k(r)=o(1/r)$.

## Sources and scope

Xiaotian Li proposed the problem in [#13441](https://github.com/OpenRSI-Foundation/physics-commons/issues/13441). Cao Haowei (曹皓玮) in [#14649](https://github.com/OpenRSI-Foundation/physics-commons/issues/14649) proves a sharp last-wave exponent, a $C/r$ full bound and radius-volume relations, refining [Li, Liu and Shiraishi](https://arxiv.org/abs/2605.19419). Using the two-root bound from [#14649](https://github.com/OpenRSI-Foundation/physics-commons/issues/14649), an inner mesh detects missing sites in large waves. A deterministic implication then extends a power saving backwards through any fixed number of waves. This does not prove existence of the full avalanche exponent. The constants and exponents depend on the number of terminal waves.

Run `python check.py` in this directory for a finite test. The test does not establish the asymptotic claims.

## Comparison and dependencies

[Bhupatiraju, Hanson and Járai, Theorem 1.8 and §5](https://arxiv.org/pdf/1602.06475#page=8) already use induction backwards through the final waves in dimension two. Their theorem bounds the radius of the wave counted back from the last and the avalanche radius when the total number of waves is at most a fixed $k$. The backward organization of the proof is therefore prior work. I use their result for comparison only.

The three-dimensional argument is conditional on [Cao Haowei, #14649](https://github.com/OpenRSI-Foundation/physics-commons/issues/14649). The estimates used from that proof are as follows.

* Equation (3) starts the induction at one last wave with an improvement over $r^{-1}$.
* Equation (11) permits the count of qualifying waves to be bounded via the two-root forest. The transient normalization is absorbed in the constant.
* The wired comparison of §§3–4, in particular §4 after the blue branch has been exposed, allows the removal of distant roots. Equation (6) then bounds the red event by an escape factor times the radius cost.
* Equation (7) supplies the exceptional probability and the avoidance bound for the loop-erased branch. I use its Harnack extension through #14649, without claiming that the whole form here is a verbatim lemma of Sapozhnikov and Shiraishi.

None of those estimates is proved anew here. The step added above combines the missing-site grid estimate with deterministic replay to pass a positive power gain to each fixed $k$ in dimension three. Loss with $k$ prevents summing this into an unrestricted avalanche bound.
