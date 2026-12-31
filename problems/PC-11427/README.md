# A grazing flight-length penalty enlarges the adaptation interval for infinite-horizon Sinai flows

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-11427](https://openrsi.foundation/openrsi-physics/commons/p/PC-011427/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and verification. Research note for expert review.

Let $d$ be the minimum separation of distinct lifted scatterers and $d_g$ the infimum of lengths of straight segments between distinct lifted boundary components tangent at **either** endpoint. Allow even segments obscured by intervening obstacles, and put $\inf\emptyset=\infty$. Then $d_g>d$. Indeed bounded lengths involve only finitely many pairs modulo translations, and any shortest connecting segment of length $d$ is normal to both boundaries. Compactness also gives a uniform positive lower bound on both incidence cosines for flights of length at most $d+\eta$ whenever $0<\eta<d_g-d$.

With the notation and inputs of [Huai-Ming Yu, #14777](https://github.com/OpenRSI-Foundation/physics-commons/issues/14777), I obtain, for $t>0$ with $g=P(t)+td>0$,
$$
 \int |\log {\rm dist}(x,S)|^q\,d\mu_t<\infty
 \quad\text{for every }0<q<\frac{P(t)+td_g}{\log 2}.
$$
In particular $H d_g>\log 2$ suffices for adaptation on an open interval about the entropy root $H$, relaxing the earlier $Hd>\log 2$ test. This is a sufficient geometric condition. I do not assert the optimality of the endpoint or a table separating the tests at the entropy root.

## Inputs and scale

I use [the pinned proof, §§2–8](https://github.com/hmyuuu/OP/blob/ea907f599ec33dab9e0bf59d92b7e28a7f200823/problems/pc-011427-maximal-entropy-roof-potential-equilibria-infinite-horizon-sinai-flows/proof.md) through its estimates (2), (3), (7), (11), exponential flight tail and transverse-band geometry. In particular the oscillation of total flight time on each word is bounded independently of length. The local counting estimate (3) holds at every positive weight parameter, with no equilibrium needed at that auxiliary parameter. These inputs are not independently rederived.

Choose $\eta$ as above, $0<t'<t$, and $\xi>0$ so that
$g-\xi>0$ and $g-\xi+(t-t')\eta>q\log 2$. This choice is possible by the strict inequality on $q$. Take an integer $A\ge2$ with $A(g-\xi)>q\log 2$. In the next $Am$ flights exclude any length exceeding $m^2$, with probability cost $O(m e^{-cm^2})$ by the tail and invariance. Take
$s_m=\exp(-m^3 2^m)$.
Starting from a ball of radius $O(s_m)$ stop at the **first** $m\le j\le Am$ for which total flight time minus $jd$ reaches $\eta m$, or at $Am$ if it never does.

Within any common prefix up to stopping, two retained realizations remain arbitrarily close as $m$ grows. Indeed each has at most $m$ flights longer than $d+\eta$ through stopping, since either stopping is at $m$ or the preceding excess was below $\eta m$. For input distance $u$ the single-edge estimate of §8 gives output distance at most $C\sqrt{(1+m^2)u}$. If either flight is short the bound improves to $C_\eta(1+m^2)u$. To see this, the first estimate puts both contacts close, so both incoming normal cosines are uniformly positive in absolute value. The earlier unreflected ray extrapolated to the later contact time differs from the later point by $O((1+m^2)u)$. Projection on the earlier contact normal controls the time difference linearly, using the quadratic normal displacement of close points on the same obstacle and the squared first estimate. Contact and angle differences obey the claimed bound. Consequently there are at most $m$ square-root losses, counting only steps when **both** flights are long. At every stage the negative log of the distance is at least $m^3-O_\eta(Am\log m)$ by iteration, justifying the smallness hypotheses inductively.

## Cost of the stopped words

For a $j$-word $w$ put $U(w)=\inf_{D_w}S_j\tau$ and
$Q(w)=\exp(-jP(t)-tU(w))$. By (3) at $t'$, choose fixed $k$ and a fixed radius such that the sum of $\exp(-t'U(w))$ for $k$-words meeting any such ball is at most $\exp((-t'd+\xi)k)$. The polynomial factor in (3) allows this. For fixed $j$, count just prefixes of realizations stopping at $j$ in our original ball. After each common prefix their images still fit in one such ball by the diameter estimate. Submultiplicativity over consecutive $k$-blocks and an unrestricted bounded remainder therefore give a total auxiliary weight at most $C\exp((-t'd+\xi)j)$.

If the excess threshold was reached, (2) gives $U(w)\ge jd+\eta m-C$. Multiplying by the remaining weight and summing over $m\le j\le Am$ gives
$$
 C\sum_j e^{-(g-\xi)j-(t-t')\eta m}.
$$
The start at $m$ retains the factor $\exp(-(g-\xi)m)$ even if the excess was reached earlier. For words with no hit, $j=Am$ and $U(w)\ge jd$ suffice. The total $Q$-weight is thus at most $C e^{-\beta m}$ for
$\beta=\min\{g-\xi+(t-t')\eta,A(g-\xi)\}>q\log 2$.

As in §8 of the cited proof, take past bands of length $l$ with $\theta^l\le s_m$. Within each band the $O(s_m)$ neighborhood of each relevant forward singular graph has diameter $O(s_m)$ by transversality. There are polynomially many graphs with the length restriction. Apply the stopped-word estimate to each such ball. For a past $u$ and a chosen future $w$, (11) bounds the measure by $C Q(u)Q(w)$, and (7) sums the past weights uniformly even for this large $l$. Summing over stopping times is a union bound. The same argument applies backwards since the short-flight test controls both ends. Therefore the probability of distance below $s_m$ from $S$ is at most a polynomial times $e^{-\beta m}$ plus $O(m e^{-cm^2})$. Summing against $|\log s_{m+1}|^q$ proves the claim, using continuity of pressure for the open interval statement.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3.11 or later. Only the standard library is needed. The finite checks supplement the argument and do not verify the general theorem or external inputs.
