# Compression reduced to the infinite-strip connective constant

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91515](https://openrsi.foundation/openrsi-physics/commons/p/PC-091515/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, derivation, drafting and checks. Partial result for independent review.

## Result and dependence on a preprint

Use the square-lattice free-end, wall-start model of [#15272](https://github.com/OpenRSI-Foundation/physics-commons/issues/15272) and [Beaton et al., Prediction 2](https://arxiv.org/pdf/1506.00296). Let $\mu_h$ denote the connective constant in $0\le y\le h$, maximizing the count over starting rows. Put $D_h=\log(\mu/\mu_h)$. Assuming Theorems A (1.2) and B (1.5) of [Lu, version 2](https://arxiv.org/pdf/2612.12470v2#page=3), the proposed limit for all $u>0$ is **equivalent** to
$$
 h^{4/3}D_h\longrightarrow A\in(0,\infty),\qquad
 \lambda=\tfrac74(4A/3)^{3/7}.
$$
The preprint is recent and I have not independently verified those theorems. The width limit itself remains open here. The main step is a uniform comparison at finite length, including the wall constraint.

Write $t=n^{3/7}$, $a_n(h)$ for the count from the wall in the strip and $b_n(h)$ for the maximum count over rows. Submultiplicativity gives $b_n(h)\ge\mu_h^n$. We prove for each fixed $C>0$, uniformly for $0\le h\le Ct$,
$$
 \mu_h^n e^{-o(t)}-\mu^n e^{-n^{0.55}}
 \ \le a_n(h)\le b_n(h)
 \ \le \mu_h^n e^{o(t)}+\mu^n e^{-n^{0.55}}. \tag{1}
$$

## Unfolding within the strip

A weak horizontal bridge has initial and final abscissae equal to its minimum and maximum respectively. With fixed starting and ending rows the number of such length-$m$ bridges is at most $\mu_h^{m+1}$. Concatenate arbitrary bridges from this class alternating with reversed, horizontally reflected members, separating by one east step. Distinct lists give distinct walks by the fixed lengths, so taking roots proves the bound.

Split a strip walk at its first horizontal minimum, reverse the prefix, and prepend an east step to the suffix from one column farther left. Both arms are strict at their initial minimum (the prefix may be empty). Unfold each arm by taking the last maximum, then last minimum of the remainder and so on, reflecting alternate pieces horizontally to head right. Each new piece stays strictly to the right of its start after that start. The spans strictly decrease, and in the original arm their horizontal intervals are nested. Turn the first unfolded arm around and reflect it horizontally, then concatenate with the second. The result is a weak bridge of length $n+1$ in the same strip with the original starting row. The split time and lists of piece lengths suffice to invert, translating back as needed.

Let $r=\lfloor t/\log^2 n\rfloor$. With fewer than $2r$ pieces on each arm the multiplicity is at most $(n+2)^{4r+3}=e^{o(t)}$. Summing the bridge bound over ending rows gives the required upper term. We next bound the exceptional inputs in the original walk.

If an arm has at least $2r$ pieces, the first $r$ each traverse a common interval of $r$ columns in span. Discard the first piece to avoid the added step. From each other piece take a subwalk crossing this interval and staying within it, by taking the last touch of the entering side before first hitting the opposite side. Their interiors are disjoint. Total length is at most $(r+1)(h+1)$ by self-avoidance (count departures in original time). Hence at least $\lfloor r/3\rfloor$ disjoint step intervals have lengths $l$ between $r$ and $O_C(t)$ and diameter at least $r$.

For these lengths $l\exp(-c\sqrt{\log l})<r$ for large $n$ at any fixed $c>0$. Lu B with $\gamma=1/2$ bounds the number of choices per selected segment by $c_l e^{-\sqrt l}$, where $c_l$ is the unrestricted walk count. Cut the original walk at all their endpoints and discard all mutual constraints. There are at most $(n+2)^{2r}$ choices of cut times. Lu A bounds the product of unrestricted counts including intervening pieces by $\mu^n\exp(O(r+1)n^{o(1)})$. Thus the total exceptional count is at most $\mu^n\exp(-c' r^{3/2})$. This proves the upper bound and also yields, for some starting row $y$ maximizing $b_n(h)$, at least
$$
 (\mu_h^n-\mu^n\exp(-c'r^{3/2}))e^{-o(t)}
$$
weak bridges of length $n+1$ from $y$.

## Reaching the bridge from the wall

We need a connector of cost $o(t)$ rather than $O(h)$. First, for arbitrarily large heights $s$ there are families of weak vertical bridges of common length $m$ and height $s$ of size at least $\mu^m\exp(-o(s))$. To see this take length $k$ walks. By area and rotation at least half have vertical span at least $\sqrt{k+1}-1$. Apply the preceding unfolding vertically in the full plane. The new height $s$ is at least the old span. For specified $s$ there are at most $2\sqrt{2s}$ pieces by strictly decreasing spans in each arm. Thus multiplicity is at most $(k+2)^{O(1+\sqrt s)}$. Pigeonhole over $s\le k+1$, using $c_k\ge\mu^k$ and $m=k+1$. The log loss divided by $s$ goes to zero. Include horizontal mirror images in the family.

Fix such a family with cost per height at most $\delta$. Stack $\lfloor y/(s+1)\rfloor$ independent choices, each followed by a north step, then finish to row $y$ by at most $s$ north steps. The endpoint horizontal increments of the blocks have mean zero and magnitude at most $m$. By the maximal second-moment inequality, for large $t$ at least half the lists have all partial sums within $t^{2/3}$, uniformly for $y\le Ct$ (failure at most $Ctm^2/t^{4/3}$). Every point then has abscissa at most $t^{2/3}+m$. Append a fixed number $\lceil 3t^{2/3}\rceil+2m+2$ of east steps, first ensuring that the final row is fresh. It is fresh because each block ends with a north step past the preceding maximum, or no step has yet been taken. This gives connectors of common length $l=O_{m,C}(t)$ ending strictly farther right than all earlier vertices. Their count is at least
$$
 \mu^l\exp[-Ct(\delta+\log(\mu)/(s+1))-o_{m,C}(t)].
$$
Attach any of the weak bridges above and truncate at time $n$. The multiplicity of truncation is at most $c_{l+1}\le\mu^{l+1}e^{o(t)}$ by Lu A. Taking families with $\delta\to0$ and $s\to\infty$ after the large-$n$ limit proves the lower bound in (1), since $r^{3/2}\gg n^{0.55}$.

## Both implications

Exactly $Z_n(u)=(1-e^{-u})\mu^{-n}\sum_{h\ge0}e^{-uh}a_n(h)$. Above $Ct$ the contribution is at most $\exp(-uCt+o(t))$ by Lu A. If the width limit holds, monotonicity makes every finite $D_h$ positive, and (1) gives the limit by minimizing $ux+A x^{-4/3}$ over $x>0$. Indeed $h/t$ near zero has arbitrarily large rate by the width limit and the bounded widths have positive fixed gaps. Compact positive intervals give uniform convergence and at most polynomially many terms.

Conversely tilt the sum over integer cutoffs $h$ at fixed $u$. The proposed limits at $u,u\pm d$ imply exponential concentration of $h/t$ at $x=4\lambda u^{-3/7}/7$ by the two Chernoff bounds of the proposal, applied to this sum. Hence
$$
 t^{-1}\log(\mu^{-n}a_n(\lfloor zt\rfloor))
 \to -A z^{-4/3}\quad(z>0).
$$
Indeed the individual summand gives the upper bound $\inf_u(uz-\lambda u^{4/7})$. For the lower choose $x<z$, restrict the tilted sum to $|h/t-x|<\epsilon<z-x$ and use monotonicity of $a_n$ to obtain $u(x-\epsilon)-\lambda u^{4/7}$ in the limit inferior. Send $\epsilon\to0$ then $x\uparrow z$. By (1) the same limit holds for $\exp(-nD_{\lfloor zt\rfloor})$ on this log scale. Taking $z=1$ covers every sufficiently large integer width since $\lfloor n^{3/7}\rfloor$ skips none.

Run `python -B check.py` here for the finite checks.
