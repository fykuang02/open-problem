# PC-91155 · A contact-chain test for quadratic confinement of Lorentz rays

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091155/) · [Proposal and prior bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/10230) · [Work log](log.md) · [Check](check.py) · [Output](check_output.txt)

## Result and scope

We give a sufficient condition for the $n^2$ tail using only **surviving configurations of a strip of length $3n$**. The condition counts chains connecting two transmitting trajectories by contacts with arbitrary intermediate trajectories. An intermediate component may be open. There is no required winding witness. A simultaneous necessary obstruction to failure is given in Section 4. Neither the proposed new moment estimate nor the unconditional quadratic scale is established here.

[Li, Lemma 4.3 and Corollary 1.4](https://arxiv.org/pdf/2010.05900v3) uses two switches at a winding barrier and proves a tenth-power upper scale. [Gu and Hao, Appendix A](https://arxiv.org/pdf/2609.14949v1) discuss the label collision method. [Zhang and Cui, Sections 6–11](https://raw.githubusercontent.com/DelicateNorman/cylinder-mirror-time/ce903b45bcd6d06ac22b915119a0f199ff10308c/proof.md) combine these ideas to obtain the seventh-power bound and give the two-terminal representation. Our differences are an arbitrary number of switches, the use of all eligible contacts including open intermediates, normalization by the singly visited sites of the resulting return, and an exact identity for direct contacts. We use the seventh power only as a comparison.

## 1. Surviving configurations and contact routes

Use circumference $2n$, fixed $0<p<1$ and the three i.i.d. local pairing probabilities $\pi=(1-p,p/2,p/2)$ in the order of the question. In a block of $b$ columns wire all but two of the left ports by an arbitrary fixed matching $s$. Denote the two free ports by $a,b_0$ in a fixed order. All right ports remain open. Components are paths between terminals or cycles. Indeed the physical edges and external wires, viewed as vertices with local passages as links, have degree two except at the terminals. No component repeats a physical edge. A vertex of the lattice can be visited twice.

On survival $S$, the two left terminals have distinct paths $T_1,T_2$ to the right. On extinction $D$, one path $P$ joins $a$ to $b_0$. Put $\delta_s=\Pr_s(D)$. For components $U,V$ of a survivor, write $m(U,V)$ for the number of sites where they both have a passage, for $U\ne V$. At each such site each visits exactly once.

For $k\ge1$ take all sequences of distinct components
$$
 T_1=C_0,C_1,\ldots,C_{k-1},C_k=T_2.
$$
Choose a contact $u_i$ between $C_{i-1}$ and $C_i$ for each $1\le i\le k$. On every internal component choose an arc between its two marked contacts. Paths have one such arc, cycles two. Denote these data by $\gamma$. They specify a walk from $a$ along $T_1$ to $u_1$, along the chosen arcs and finally out along $T_2$ from $u_k$ to $b_0$. Its steps can include the external wires.

At each $u_i$ reconnect the incoming and outgoing half-edges of this walk, and pair the two remaining half-edges. Write $\beta_i$ for that pairing. This is a genuine change, since the passages belonged to distinct components. The marked sites are distinct since a site has only two passages. The walk uses no physical edge twice. At every marked site the walk uses only its newly prescribed passage. It cannot have any further visit to the same site, as each of the two original components visited it just once, at the ends of their selected pieces. Thus these switches produce a member of $D$ whose $P$ is exactly the specified walk.

Let $r_\gamma$ be the number of sites visited **exactly once** by this walk. In particular $k\le r_\gamma\le 2nb$. Define on $S$
$$
 H_k=\sum_{\gamma}
 \binom{r_\gamma}{k}^{-1}
 \prod_{i=1}^k\frac{\pi(\beta_i)}{1-\pi(\beta_i)} .
 \tag{1}
$$
Each term is computable from the survivor. No image probabilities or estimates of the stopping time enter this definition.

## 2. Inverse budget

For each fixed $k$,
$$
 \mathbb E_s[{\bf1}_S H_k]\le \delta_s .                       \tag{2}
$$
Fix an image in $D$. Orient $P$ from $a$ to $b_0$. All marked sites are among its $r$ singly visited sites, and their order is determined by $P$. For each subset of size $k$ one needs only the old pairings $\alpha_i\ne\beta_i$ there. This reconstructs the environment. It also determines the route uniquely if valid, since the successive segments of $P$ between marks identify both the components and the chosen arcs. In particular one cannot freely permute the marked contacts.

The ratio of survivor probability to image probability is $\prod_i\pi(\alpha_i)/\pi(\beta_i)$. After including the factor in (1), for this subset the sum over all choices of the old pairings is at most
$$
 \binom rk^{-1}\prod_{i=1}^k\sum_{\alpha_i\ne\beta_i}
              \frac{\pi(\alpha_i)}{1-\pi(\beta_i)}
 =\binom rk^{-1}.
$$
This proves (2) by summing over subsets and images. Equivalently, on the extinction side select a uniform $k$-subset of the singly visited sites if possible and resample each selected pairing independently conditional on changing it. The left side of (2) is the probability of extinction and obtaining a valid inverse route by this experiment. Inequality (2) applies to each $k$ individually and to convex combinations, without an unweighted sum over $k$.

For one switch there is also an exact identity. On $D$ let $r_R$ count singly visited sites of $P$ where the other passage belongs to a right-to-right path. At such a site either different pairing gives two through paths. If instead the other passage belongs to a closed component, the switch merely incorporates that cycle into $P$. Consequently
$$
 \mathbb E_s[{\bf1}_S H_1]
  =\mathbb E_s[{\bf1}_D r_R/r],
$$
with the ratio zero at $r=0$. One may strengthen this by replacing $r_\gamma$ in (1) for $k=1$ by $r_R$ of the switched configuration. The same count then gives exactly $\Pr_s(D,\ r_R>0)$.

## 3. A criterion in a strip of length $3n$

Return to $b=3n$. Let $h_s=\sup_{k\ge1}\mathbb E_s[H_k\mid S]$, taken as $+\infty$ if survival has zero probability. Equation (2) gives $\delta_s\ge h_s/(1+h_s)$. We claim that
$$
 \inf_s h_s\ \ge\ c_p/n                                         \tag{3}
$$
at every sufficiently large width implies the full simultaneous section bound in the question. Here $s$ ranges only over two-free-port entrance matchings and $k$ may depend on $s$.

Indeed on survival the right boundary has exactly two free ports and otherwise a matching. Iterate independent blocks with this updated entrance. The conditional probability to survive $j$ blocks is bounded uniformly over the initial state by $(1+c_p/n)^{-j}$. To pass back to the unwired slab, suppose it has $l$ left-to-right paths. The remaining left ports are matched, hence $l$ is even. Choose the two-free-port entrance uniformly, independently. To do so, match all $2n$ ports and two new labeled terminals uniformly and condition on the new terminals not being paired together. Before conditioning, superposition with the slab's left returns induces a uniform pairing of the $l$ exit ports and two new terminals by permutation symmetry on these $l+2$ endpoints. The probability of both terminals transmitting is $l/(l+1)$, an event excluding their direct pairing. After conditioning it is therefore $(2n+1)l/[2n(l+1)]$, at least $2/3$ if $l>0$.

Thus the unwired probability of any crossing in $3nj$ columns is at most $\tfrac32(1+c_p/n)^{-j}$. If a ray from the section exceeds $M$ on the right, its last entrance before the first exit produces such a crossing with $j=\lfloor M/(3n)\rfloor$. Reflection gives the other side. For $M\ge6n$, $n\ge c_p$,
$$
 \Pr(R_n>M)\le 3\exp[-c_p M/(12 n^2)].
$$
This is uniform over the starting edges in the same sample.

## 4. A simpler hierarchy and an obstruction to counterexamples

Set $\lambda_p=\min_\beta\pi(\beta)/(1-\pi(\beta))>0$. Count routes on a survivor by
$$
 B_k=\sum_{C_1,\ldots,C_{k-1}}2^{\#\{\text{internal cycles}\}}
       \prod_{i=1}^k m(C_{i-1},C_i),
$$
with the distinctness and endpoint conventions above. Let $B_k(L)$ count those with $r_\gamma\le L$. Since $\binom{L}{k}\le L^k/k!$, we have
$$
 H_k\ge k!\lambda_p^k B_k(L)/L^k \qquad(k\le L\le6n^2).
$$
For instance each of the following conditional bounds, uniformly over entrances for large $n$, suffices for the quadratic scale.

* $\mathbb E_s[m(T_1,T_2)\mid S]\ge c n$.
* $\mathbb E_s[\sum_{C\ne T_1,T_2}m(T_1,C)m(C,T_2)\mid S]\ge c n^3$.
* For some fixed $k$, $\mathbb E_s[B_k(L)\mid S]\ge c L^k/n$, for some $k\le L\le6n^2$ which may depend on the entrance. In particular a direct contact whose new return visits at most $C n$ sites with conditional probability bounded below suffices.

If the conjectured quadratic tail fails at fixed $p$, (3) fails along a sequence of widths and entrances with $n h_s\to0$. On this **same sequence**, for every fixed $k$,
$$
 \sup_{k\le L\le6n^2}
 \frac{n}{L^k}\,\mathbb E_s[B_k(L)\mid S]\longrightarrow0 .
$$
In particular direct contacts must have mean $o(n)$ and the sum of two-step contact products must have mean $o(n^3)$. Thus possible counterexamples must suppress the whole family of normalized routes.

For comparison, with $k=2$ the proposed winding event in [Zhang and Cui, Sections 6–8](https://github.com/DelicateNorman/cylinder-mirror-time/blob/ce903b45bcd6d06ac22b915119a0f199ff10308c/proof.md) has probability at least $1/(1296n^2)$. On its intersection with survival the winding cycle contacts both paths, so $B_2\ge2$. If $\delta_s$ is less than half this event probability, (2) with $L=6n^2$ gives $\delta_s\gtrsim_p n^{-6}$. Otherwise the same lower bound follows immediately. The block argument then recovers scale $n^7$. No stronger unconditional exponent follows from this comparison.

## 5. Reproduction

Run `python -B -I -X utf8 check.py` in this directory with Python 3 and its standard library. The program enumerates all $3^4$ and $3^8$ samples for one and two columns at circumference four and $p=1/2$, using the two inequivalent entrance types. It checks the changed pairings, forced route order, uniqueness of inverse data, exact weight ratios, per-image budget and (2) for $k=1,2$. The printed moments are unconditional with the survival indicator. These finite checks test the surgery and normalization. They do not estimate (3) at growing widths. The listed verification is expert review.
