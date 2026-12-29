# Directed integer currents extend uniform-field overlap decay to β = 0.6008 and 0.5036

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-90202](https://openrsi.foundation/openrsi-physics/commons/p/PC-090202/).

## Claim

Use the two independently normalized samples in the question. Write $D=2d-1$, and $I_j=I_j(\beta)$ for modified Bessel coefficients of $e^{\beta\cos t}$. I prove
$$
 D I_1^2 I_0^{2D-2}<1\quad\Longrightarrow\quad
 \mathbb E |Q_L|^2\le C_{d,\beta}/N.
$$
In fact the second sample against the zero-field one can have any conditional law given A, independently of the zero-field thermal draw. The condition holds throughout $0\le\beta\le0.6008$ for $d=3$ and $0\le\beta\le0.5036$ for $d=4$.

## Deleting nonzero charges

For a finite subgraph G, independent uniform phases and zero field, let
$$
 c_G(q)=\mathbb E_A\left|\left\langle \exp(i\sum_z q_z\psi_z)\right\rangle\right|^2
$$
for integer charges of sum zero. Delete a vertex u with $q_u\ne0$. Orient the incident edges away from u, reversing their phases as needed, and put $r=\deg_G u$. Normalize the remaining graph by its own partition function. In the ratio defining the original expectation, the denominator, after integrating the u spin, is an average of
$I_0(\beta|\sum_{v\sim u}e^{i(\psi_v+A_{uv})}|)\ge1$.
In the numerator use the edge series with term $I_{|k|} e^{ik(\psi_v+A_{uv}-\psi_u)}$. The u integral forces $\sum k_{uv}=q_u$. Squaring after dropping the denominator and integrating the incident phases kills every cross term between distinct integer vectors. This gives
$$
 c_G(q)\le
 \sum_{\sum k_{uv}=q_u}
 \left(\prod_{v\sim u} I_{|k_{uv}|}^2\right)c_{G-u}(q'),
 \qquad q'_v=q_v+k_{uv}
$$
on the neighbors, with other remaining charges unchanged. The expansions are absolutely convergent and all bounds after phase integration are nonnegative. This squares the edge cost while paying for the constant Fourier coefficients on the entire star.

## Encoding by a single walk

Start with charges $+1,-1$ at distinct x,y. Always delete the first nonzero charge other than y in a fixed ordering. Stop at zero charges, whose moment is one. Empty choices cost zero. Every contributing history gives directed edge counts, with $|k|$ copies in the direction of the sign and none in reverse. Its divergence is the initial charge, because the undeleted charges record the original ones plus net arrivals from deleted vertices. The used edges form a connected support. After the first deletion, each vertex being deleted received a nonzero net contribution and hence was already attached. No disconnected cycles can be added after the stopping rule. Conversely the directed counts determine every deletion and choice by the deterministic rule.

The directed multigraph therefore has an Euler walk from x to y. Choose one deterministically, recording only its vertex sequence on the simple torus graph. It recovers the directed counts and hence the history, even for repeated traversals. It never immediately reverses because both orientations of an edge cannot be used. In particular the number of length m histories is at most $(D+1)D^{m-1}$. This encoding does not charge a multiplicity for ordering parallel copies of the same directed edge.

There are at most m deletions because each deletes at least one unit of edge count. The total number of examined star edges, including zero choices, is at most $1+Dm$, as after the first deletion every deleted vertex has lost at least one neighbor. By the Bessel ratio inequality $I_k/I_0\le(I_1/I_0)^k$ for $k\ge1$ (the log-concavity argument in #2276), the weight is at most
$$
 I_0^2 (I_1^2 I_0^{2D-2})^m.
$$
One may see log-concavity directly by convolving the sequence $(\beta/2)^j/j!$ on nonnegative integers with its reflection. Both Toeplitz matrices have nonnegative ordered second minors by decreasing ratios. The same holds for their product by finite truncation and Cauchy–Binet.

Putting $\kappa=D I_1^2 I_0^{2D-2}$, this proves
$$
 c_G(\delta_x-\delta_y)\le I_0^2\,(D+1)\kappa^{\operatorname{dist}(x,y)}/[D(1-\kappa)]
$$
on the torus. Conditioning on A in the overlap, the field correlation has modulus at most one. Thus each off-diagonal term is bounded in expectation by the square root of this last bound. The distance shells have cardinality at most $C_d(1+r)^{d-1}$ uniformly in side length by choosing shortest lifts. Summing and including the diagonal yields the claim.

## Relation to earlier work

In the setting of [#1992](https://github.com/OpenRSI-Foundation/physics-commons/issues/1992), [#2276](https://github.com/OpenRSI-Foundation/physics-commons/issues/2276) gives thresholds 0.428104 and 0.296008 and a separate strong-field result. I average squared correlations before counting paths. The approach adapts the star deletion idea in the Ising blue-bond work [#2686](https://github.com/OpenRSI-Foundation/physics-commons/issues/2686) to integer rather than binary flow. The sensitivity tests of [#2286](https://github.com/OpenRSI-Foundation/physics-commons/issues/2286) and [#13341](https://github.com/OpenRSI-Foundation/physics-commons/issues/13341) address the other regimes.

See [Okuyama, Ohzeki and Nishimori](https://arxiv.org/abs/2611.14109), [the earlier fixed-field proof](https://github.com/QingyunQian/OpenProblemHunter/blob/a97fe14231fee016c00c830cb57578fcc925b62b/problems/PC-090202-strict-field/bounds.md), and the star method in [Pei](https://arxiv.org/abs/2609.22301).

## Scope and verification

This gives a sufficient high-temperature region for the full overlap. The general low-temperature question at weak or intermediate field remains open. The checks enclose both endpoints by rational series and reconstruct completed current assignments on small graphs with repeated traversals. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
