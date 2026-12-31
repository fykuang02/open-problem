# Recycling every failed fusion gives exponentially small loss in even-cat amplification

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90335](https://openrsi.foundation/openrsi-physics/commons/p/PC-090335/). Related threads include [#3033](https://github.com/OpenRSI-Foundation/physics-commons/issues/3033) · [#3298](https://github.com/OpenRSI-Foundation/physics-commons/issues/3298) · [#3315](https://github.com/OpenRSI-Foundation/physics-commons/issues/3315) · [#3316](https://github.com/OpenRSI-Foundation/physics-commons/issues/3316) · [#3928](https://github.com/OpenRSI-Foundation/physics-commons/issues/3928) · [#12484](https://github.com/OpenRSI-Foundation/physics-commons/issues/12484).

For part (b), let $x=|\alpha|^2$ and $R(x)$ be the deterministic rate from the even cat of size $x$ to the even cat of size $2x$. I obtain
$$
R(x)\ge 2/5-O(e^{-3x/16}),\qquad R(x)>0.39999999\quad(x\ge100).
$$
This improves the displayed $0.399818$ guarantee at $x=100$ and the order of the guaranteed loss in [the replenishment proof](https://github.com/yuema137/physics-commons-tasks/blob/96b337d735176d555052f28427fff66821aa3d13/results/pc-090335-cat-replenishment/proof.md). It leaves a gap to the [converse](https://github.com/DTitovAI/physics-commons-research/blob/8ad42b750acf8b2bf045ca875532c0deae22ebd3/pc-90335-optical-recycling/proof.md). The new step is a refinement of the failure outcomes of the [Qian–Yu fusion](https://github.com/QingyunQian/OpenProblemHunter/blob/cd49d59036712119c2639310d12f5b9d7ef834b4/problems/PC-090335-cat-pairing/README.md), followed by a change of the traffic ratios.

## Resources and first harvest

Write $s_y=e^{-2y}$ and $s=s_x$. The size-$y$ cat with flag $e=\pm1$ is $(|\sqrt y\rangle+e|-\sqrt y\rangle)/\sqrt{2(1+e s_y)}$. I use the first harvest of #12484 without change. Split two inputs equally on a balanced splitter. With $B_y=|\sqrt y\rangle+|-\sqrt y\rangle$ the output is $(B_{2x}|0\rangle+|0\rangle B_{2x})/[2(1+s)]$. Tap $t$ off the second port, leaving $w=2x-t$. The component of tap vacuum orthogonal to the two tap cats heralds the first-port target. Odd tap parity leaves an odd reserve. For the even-cat outcome also project the first port off its even cat to isolate the even reserve. Since the vacuum probability of an even cat is $\operatorname{sech} y$, the respective target and total reserve probabilities are
$$
p=\frac{(1+s^2)(1-\operatorname{sech} t)}{2(1+s)^2},\qquad
r=\frac{(1-s_t)(1-s_w)+(1+s_t)(1+s_w)(1-\operatorname{sech}(2x))}{4(1+s)^2}.
$$
Thus $p,r\le1/2$, $p\ge1/2-s-e^{-t}$ and $r\ge1/2-3s$. The last two estimates use $s_ts_w=s^2$.

## A complete two-arm fusion instrument

Tap positive amounts $u_j$ off two flagged inputs of sizes $y_j$, retaining $a,b>0$ with $a+b=2x$. For one arm and flag $e$ use a virtual filter $K$ on the two coherent tap signs sending them respectively to $\sqrt{1-s_u}|+\rangle$ and $e\sqrt{1-s_u}|-\rangle$, with orthogonal labels. On the same vectors the complementary map $L$ sends **both** to $\sqrt{s_u}|f\rangle$. The two Gram matrices sum to the input Gram matrix with diagonal 1 and off-diagonal $s_u$. This is an isometry into two orthogonal outcome spaces. All subsequent label measurements are pulled back to one destructive POVM on the taps, extended arbitrarily off the input span. No label ancilla is required.

* An $L$ branch returns the original-parity cat at reduced size. If just one filter passes, measure its label in the symmetric/antisymmetric basis to leave another known-parity cat. If neither passes both cats are already separate.
* If both pass, the original flags cancel in the kept-sign expansion. In the symmetric/antisymmetric label basis $0,1$ measure $(00\pm11)/\sqrt2,01,10$. The first two outcomes pick equal or opposite signs with positive coefficients. A phase flip if required and a passive rotation give the even target. The last two give product parity cats. The two successful projections each have conditional probability $(1+s_as_b)/4$.

Consequently success has probability
$$
P=\frac{1+s^2}{2}\prod_{j=1}^2\frac{1-s_{u_j}}{1+e_js_{y_j}}.
$$
Every other outcome leaves **both** arms in a product of flagged cats. For any common $0<c\le P$, use this POVM with probability $c/P$ and otherwise simply read the two tap parities. The latter always gives a product of flagged cats at the retained sizes, as follows by projecting each coherent pair on its even or odd part. This randomization can be incorporated in the POVM. Each trial now gives a target with probability $c$ and a reusable pair with probability $z=1-c$, independently of incoming flags.

## Constant gaps

Take $x\ge16$, $t=3x/16$, $m=3/4$, $K=\lfloor(x-t)/(2m)\rfloor-1$. At bin $i=-K,\ldots,K$ retain sizes $x+d_i,x-d_i$, where $d_i=(i+K+1)m$. A large input comes from the bin to the right or a fresh reserve, a small one from the left or a fresh source. All taps are at least $m$ since $d_{-K}=m$ and $d_K+m\le x-t$. All input sizes exceed $t\ge3$. We may take $c=3/10$ since
$$
P\ge\frac{(1-e^{-3/2})^2}{2(1+e^{-6})^2}>3/10.
$$
The last inequality follows already from $e^{3/2}>4.48$ by the exponential series.

Use traffic $q_i=z^{|i|}$. Both neighbors can accommodate $zq_i$ since each has quota at least this large. The large output at $-K$ and small output at $K$ are the only boundary losses. Thus with $S=\sum q_i$, targets per steady round are $H=cS$, and the fresh demand **per kind** is
$$
F=S-z(S-q_K)=H+z^{K+1}.
$$
In particular $1-H/F\le z^{K+1}/c$. Crediting only the double-pass failures would leave an additional loss throughout the interior.

## Deterministic rate and constants

Fix a finite number $J$ of rounds, and small $\epsilon>0$. Use $\lfloor nq_i\rfloor$ trials in each bin and require rounded-down fractions $c-\epsilon,z-\epsilon$ of its count for targets and reusable pairs. Route exactly the latter quotas except at the boundary. They fit by monotonicity of the floor. Symmetry gives equal deterministic total fresh demand $A_n$ of each kind, with
$$
A_n/n\to S+(J-1)[F+\epsilon(S-q_K)].
$$
Use $M_n=\lceil A_n/(r-\epsilon)\rceil$ first-harvest pairs and $A_n$ additional sources. Require $A_n$ reserves and $\lfloor(p-\epsilon)M_n\rfloor$ first-harvest targets. Conditional on the history all trial inputs are products with known flags. A union bound over the finitely many binomial quotas gives vanishing shortage probability. On any shortage output the prescribed number of vacua, otherwise trim to the exact target count. The whole-block trace error is at most twice the shortage probability. Linear budgets with bounded rounding errors give every strict subrate for all large input counts by discarding the unused inputs. Taking first $\epsilon\downarrow0$, then $J\to\infty$ in these bounds gives
$$
R(x)\ge(p+rH/F)/(2+r).
$$
Now $(13/24)\log(10/7)>3/16$ (use $\log(10/7)>6/17$), so $z^{K+1}=O(e^{-3x/16})$. For $x\ge100$, $K+1\ge54$, $z^{54}<5\cdot10^{-9}$, $e^{-t}<10^{-8}$ and $s<10^{-14}$. Substitution in the bound, using $2+r\le2.5$, gives the advertised strict inequality. No claim of optimality is made.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
