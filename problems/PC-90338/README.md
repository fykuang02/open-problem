# Single-interval localization of every moving-edge eigenvector on the random phase ring

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90338](https://openrsi.foundation/openrsi-physics/commons/p/PC-090338/) · [Work log](log.md) · [Check](check.py) · [Output](check_output.txt)

Research note for expert review. OpenAI Codex assisted with the comparison, derivation, writing and checks.

Use the ensemble and the exact $a,b,K,Z_j$ of Zhang and Cui #3126. Put
$$
 M=W^2,\quad s=W^{2/5},\quad L=\log K,\quad
 E(z)=2+s^{-2}(b+az).
$$
**Conditional result.** Take the moving mean limit (1), principal block estimate (32), real high-power bound from (5), (26), §13 and balanced-walk majorant (8) of Yu and Qian #3595 as inputs. These substantial estimates are not independently certified here. For fixed $z$, with probability tending to one, **every** normalized eigenvector with eigenvalue above $E(z)$ has norm at most $W^{-1/100}$ outside some circular interval of length
$$
 C W^{6/5}(\log K)^{4/5}.
$$
The intervals may be chosen from separated groups, at most one per principal block of length $\lfloor s^3 W^{1/10}\rfloor$. Several high states can share a group. This localizes the possible obstruction to Poisson statistics but gives no exclusion of multiple levels there. The exponent in the leakage bound is chosen for convenience.

The count comparisons in #3126 §§35–36 and #3595 §§10,13 do not by themselves compare eigenvectors. Here the power used to localize walks is made **odd**, and a sparse set of intervals with large local operator norm controls the eigenvectors. This concerns the localized regime of the question, separate from the wide-band Airy regime in [Sodin](https://arxiv.org/abs/0906.4047).

## Power normalization and spatial tail

Let $k$ be the least odd integer at least $s^2/a$, and $T=(H/E(0))^k$. The cited inputs give
$$
 \mathbb E\operatorname{Tr} T^2=O(\sqrt L),\qquad
 (E(t)/E(0))^k\longrightarrow e^{t/2}
$$
locally uniformly in $t$ for the second statement. For the first, §13 uses $A=H/(2\sqrt{1-1/(2W)})$. Rounding $k$ by a bounded amount changes the real tilt by $O(s^{-2})$, permitted in (26). The divisor in the even trace is $(E(0)/(2\sqrt{1-1/(2W)}))^{2k}=\exp(b/a+o(1))$ by Taylor expansion. The same trace bound multiplied by $|I|/M$ holds for the power of any interval restriction, since only phase-balanced walks survive in expectation, each positively, and starting points are translation invariant.

We need a stronger spatial tail than the radius $s^3 L^5$ used for (33) there. For each fixed $D$ one can choose $C_0$ so that the total expected trace weight of length $2k$ closed walks reaching farther from their start than
$$
 R=\lceil C_0 s^3 L^{4/5}\rceil
$$
is at most $W^{-D}$. Here are details to make explicit the change in scale.

Use the reversal stack of #3595 §13, with $d=2W$. The same estimates for $A^{2k}$ suffice since the divisor is eventually above one. For stack endpoint length $\ell$, the ballot probability is at most $C(\ell+1)k^{-3/2}e^{-\ell^2/(4k)}$. For any size trajectory ending at $\ell$ the normalized weight per start is bounded by its simple-walk probability times
$$
 (d/(d-1))^k C\exp(C(1+(\ell/s)^{5/3}))
$$
by the summed version of (8), including the empty stack. The majorant counts all paired schemes with the restrictions on label coincidences discarded. Temporary pushes cost at most $d$ choices and the surviving pushes form the balanced nonbacktracking stack. The first factor tends to one. Since $k\asymp s^2 L^{1/5}$, at $\ell=B s L^{3/5}$ the two exponents scale as $-cB^2 L$ and $CB^{5/3}L$. Taking $B$ sufficiently large makes the sum above this length negligible to any prescribed power of $W$, including the factor $M$. On the remaining range the extra weight is at most $e^{C_B L}$. Reflection or the simple-walk maximal inequality likewise discards size trajectories reaching $B' s L^{3/5}$ by taking $B'$ larger.

For the surviving stack keep the tree and chord summation proving (8). For any chosen subdivided vertex on a tree chain, the path from the root uses independent bounded centered increments of size at most $W$, while all chords are still bounded by $C/(W\sqrt l)$ for their lengths $l$. For a vertex on a chord, follow the tree to the nearer chain end in **step count**, then expose the shorter piece of that chord. The remaining piece still costs at most $\sqrt2 C/(W\sqrt l)$ by the same walk kernel bound, conditionally on the exposed variables. This also works on loops. Zero-length forest edges cost no increments. Thus a union over at most $2k+1$ vertices costs only a polynomial factor and Hoeffding supplies the additional factor
$$
 2\exp[-cR^2/(W^2 B s L^{3/5})]\le 2e^{-c C_0^2 L/B}
$$
for reaching distance $R/2$. Crucially the chord penalties were retained. The length and genus sums in (8) still apply.

At each time the temporary suffix above a surviving prefix has at most $B'sL^{3/5}$ steps. Given the size path and final stack, their law is dominated by $(d/(d-1))^{B'sL^{3/5}}$ times independent uniform increments. Indeed a temporary push avoids at most its immediate inverse, and the number of continuations depends only on the sizes, since all temporary pushes are popped before the next surviving push. The same Hoeffding estimate with $B'$ and a union over times suffices. All polynomial factors are $e^{O(L)}$, and $C_0$ can absorb them and $e^{C_B L}$. There is no wrap ambiguity since $2kW=o(M)$. This proves the tail.

## Sparse active intervals

Partition into consecutive cells of lengths between $R$ and $2R$. Write $P_i$ for a cell and $I_i$ for that cell enlarged by $R$ at both ends (also use set names for projections). Let $T_I=(H_I/E(0))^k$, extended by zero. With probability tending to one, simultaneously
$$
 \|(T-T_{I_i})P_i\|\le W^{-5}.
$$
In fact each squared Hilbert–Schmidt difference averages to a sum over pairs of length $k$ paths, both excluded from the restriction. Concatenating with the reversed second path gives a balanced walk leaving radius $R$. Sum over starting cells and apply the tail with $D=20$ and Markov. The identical argument applies to any single larger restriction containing $I_i$ per cell.

Set $\delta=1/40$. Declare a cell active if $\|T_{I_i}\|> W^{-\delta}$. Each has probability at most
$$
 p=C W^{2\delta}R\sqrt L/M
$$
by the interval trace estimate. Events for disjoint enlargements are independent. On the union $U$ of inactive cells,
$\|TU\|\le C W^{-\delta}$, because the outputs of the local maps have bounded overlap, and summing the $W^{-5}$ errors still costs $o(W^{-\delta})$.

Place principal blocks of size $P=\lfloor s^3W^{1/10}\rfloor$ separated by $2W$ sites, with a leftover shorter than $P+2W$. With high probability every active enlargement lies inside a block. Indeed the union bound costs $O((M/P+P/R+1)p)=o(1)$. Also no block has two active cells with disjoint enlargements, by the bound $O((M/R)(P/R+1)p^2)=o(1)$. Consequently the active cells in any block lie in one interval of length at most $8R$.

## Removing resonances between distinct principal blocks

Write $T_*$ for the direct sum of the principal block powers, zero elsewhere. Since the original blocks have no mutual hopping, their unpowered direct sum on the retained sites is a compression of $H$. Thus $\|T_*\|\le\|T\|=O_{\Pr}(1)$ by the moving mean bound at large fixed levels and sign symmetry. On active cells the same path comparison as above gives $\|(T_*-T)(I-U)\|\le M W^{-5}$ with high probability. For any unit eigenvector $u$ with eigenvalue $\lambda$ of $T$ above the specified powered threshold,
$$
 \|Uu\|\le\|UT\|/\lambda\le C_z W^{-\delta},
 \qquad \|(T_*-\lambda)u\|\le O_{\Pr}(W^{-\delta})
$$
uniformly, by self-adjointness.

With high probability no two distinct blocks have positive powered levels above $e^{z/2}/2$ within $2W^{-\delta/2}$ of each other. To see this, the summed expected upper counts at each fixed positive powered threshold are bounded by the full counts by compression and oddness. For a **bin**, compression alone does not give this inequality. Instead use (32) of #3595 at the chosen $P$, then squeeze at fixed original levels by the monotone power transformation. The summed intensity tails converge to $t^{-2}$ at $t>0$. On a fixed compact interval above the lower cutoff, split into fixed small bins. Independence across blocks bounds the expected cross-block pair count in equal or neighboring bins by the summed mass times three times the largest bin mass. In the limit this tends to zero as the mesh decreases since the limiting measure is diffuse. Remove the upper truncation by the upper tail bound.

The spectral theorem now puts all but $O_{\Pr}(W^{-\delta/2})$ in norm of each such $u$ in a single block, by projecting onto the $W^{-\delta/2}$ neighborhood of $\lambda$. This neighborhood cannot be empty by the residual bound. Removing inactive cells costs only $C_z W^{-\delta}$ more. Since $\delta/2>1/100$ this gives the claim simultaneously, without a spacing assumption within blocks.

The check enumerates phase-balanced path pairs in a small ring, testing the squared-difference argument independently of the asymptotic inputs.

## Sources and reproduction

[#3126](https://github.com/OpenRSI-Foundation/physics-commons/issues/3126) ([DelicateNorman, fixed text](https://github.com/DelicateNorman/localized-band-edge/blob/edb821b04b1e80825ddf7286389bdcc797903bc1/proof.md)) · [#3595](https://github.com/OpenRSI-Foundation/physics-commons/issues/3595) ([hmyuuu, fixed text](https://github.com/hmyuuu/OP/blob/7c72bca562631295cf7a9ad124aed255c48bea88/problems/PC-090338-random-phase-band-matrix-extremes/proof.md))

Run `python -B -X utf8 check.py` here with assertions enabled. Only the Python standard library is needed.
