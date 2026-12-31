# A radial path large deviation principle in the superlinear plasma regime

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90783](https://openrsi.foundation/openrsi-physics/commons/p/PC-090783/). Related threads include [#5786](https://github.com/OpenRSI-Foundation/physics-commons/issues/5786) · [#6452](https://github.com/OpenRSI-Foundation/physics-commons/issues/6452) · [#6862](https://github.com/OpenRSI-Foundation/physics-commons/issues/6862) · [#8825](https://github.com/OpenRSI-Foundation/physics-commons/issues/8825).

## Statement and scale

Use the centered soft planar gas of #5786 with pair energy $-\log|x-y|$, confinement $|x|^2/2$ and Gibbs weight $e^{-\beta H}$, for any fixed $\beta>0$. Let $X(u)$ count points with squared radius less than $u$, and extend it by zero for $u\le0$. Suppose $U=R^2$, $Q/R\to\infty$, $Q/U\to0$. Put
$$
 Z(t)=\frac{X(U+Qt)-U-Qt}{Q},\quad t\in\mathbb R,\qquad v=Q^3/U.
$$
The values outside the physical interval at the left eventually play no role on compact sets. Particle number tends to infinity first. We have a large deviation principle for $Z$ in $L^1_{\rm loc}(\mathbb R)$ at speed $v$ with good rate
$$
 I(z)=\frac{\beta}{4}\int_{\mathbb R} z^2\,dt
 \quad\text{if }t+z(t)\text{ has a nondecreasing version},
 \qquad I(z)=+\infty\ \text{otherwise}.
 \tag{1}
$$
Explicitly take successive upper limits in particle number then $R$ of $v^{-1}\log P$ for closed sets, and successive lower limits for open sets.

More generally include finitely many marked values $Z(t_i)$ at distinct fixed $t_1<\cdots<t_k$ as extra real coordinates. The rate remains (1) if $b_i=t_i+x_i$ for proposed marks $x_i$ lies between the left and right limits of $t+z(t)$ at $t_i$, and is infinite otherwise. In particular for the vector alone the cost is infinite unless $b_i$ are nondecreasing, and otherwise equals
$$
 \frac\beta4\sum_{i=0}^k\int_{t_i}^{t_{i+1}}
       \operatorname{dist}(t,[b_i,b_{i+1}])^2\,dt ,
 \tag{2}
$$
with both endpoint lists extended by $-\infty,+\infty$. Indeed the pointwise nearest projection onto these consecutive intervals is monotone and feasible. Single marks recover $\beta|x|^3/12$. For two equal positive marks $x$ spaced $h<x$ apart the answer is $\beta[2x^3-(x-h)^3]/12$. The common portion is paid only once.

This extends the superlinear part of [#6862](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/a898ea2aae0d02cb799fb1d65ba3ddc6cd713d42/proof.md) and [#8825](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/d9cf41f0844fc5dccf789c0b9e86a794dcefa9e3/README.md). See also [#6452](https://github.com/wwwbxy123/physics-commons-solutions/blob/a2f0221d06683af747d492ebc8f35b1557994829/pc-90783/PROOF.md) for the exponent law through inverse temperature two. The marks concern neighborhoods, not exact integer probabilities. Their physical spacings here are of order $Q/R$, unlike the fixed radial offsets of [#8825](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/d9cf41f0844fc5dccf789c0b9e86a794dcefa9e3/multiradius.md).

## Tilt input

I use Eqs. (5)–(8) of [#6862](https://github.com/JD-AI-Research-Labs/physics-commons-pc90783/blob/a898ea2aae0d02cb799fb1d65ba3ddc6cd713d42/proof.md), based there on the [Armstrong–Serfaty local laws](https://arxiv.org/abs/1906.09848). For each fixed smooth compactly supported $d$ with $\inf d'>-1$, use their profile $D(u)=Qd((u-U)/Q)$. It satisfies their support, slope and amplitude requirements with fixed constants for large $R$. The centered linear statistic for the tilt is
$$
 Y=\int_0^\infty \frac{D(u)}{2u}(X(u)-u)\,du,\qquad
 Y/v=\tfrac12\int d(t)Z(t)\frac{U}{U+Qt}\,dt.
$$
This follows by integrating the radial potential against the signed count. Their estimates give
$$
 v^{-1}\log\mathbb E e^{\beta Y}=\tfrac\beta4\int d^2+o(1),\qquad
 \mathbb E_d |Z(t)-d(t)|\le C_{d,K}R/Q\quad(t\in K)
 \tag{3}
$$
for every fixed compact $K$ under the normalized tilt by $e^{\beta Y}$. Indeed $J(D)/v\to\int d^2/4$, and the error $O_d(Q^2/R)$ in the log partition function is $o(v)$. The same bounds hold along arbitrary sufficiently large particle numbers for each $R$. No independence of nearby counts is assumed.

## Upper bound and compactness

Work in the closed subspace of feasible path/mark pairs. Closedness follows from the distributional derivative inequality and the two inequalities $t+z(t)\le b_i$ almost everywhere to the left and $\ge b_i$ almost everywhere to the right. Monotonicity and an $L^2$ bound on each enlarged compact interval give local sup bounds on the interior, including the marks. Thus Helly selection on expanding compact intervals, a diagonal subsequence and Fatou give goodness of (1).

By (3) and exponential Markov, the local upper bound at a feasible pair has cost at least
$$
 \sup_d \frac\beta4\left(2\int d z-\int d^2\right).
 \tag{4}
$$
For each fixed test the factor $U/(U+Qt)$ tends uniformly to one on its support and the $L^1$ norm there is bounded on a small neighborhood. The supremum is exactly (1). Here are the approximation details, including the infinite-action case.

If $z\in L^2$ is feasible, its one-sided values tend to zero at both infinities. A positive value $\epsilon$ forces a segment of length $\epsilon/2$ at height at least $\epsilon/2$ to its right and a negative one forces the corresponding segment to its left. Truncate at continuity points tending to either infinity. Extend the endpoint values linearly to zero over intervals twice their absolute sizes. All derivatives in the distribution sense are still at least $-1$, and the added squared integrals vanish. Smooth by a positive compact mollifier and multiply by a factor just below one. This gives admissible tests converging to $z$ in $L^2$, proving equality by completing the square.

If the action is infinite, clip $z$ to $[-1,1]$ and truncate at continuity points. Clipping preserves the lower slope bound. On the retained interval $2dz-d^2\ge \min(z^2,1)$ for this clipped test. That integral diverges on expanding intervals, since its finiteness would again force decay at infinity and thus square integrability. At the right endpoint extend a positive test linearly down to zero at slope $-1$ and jump directly up to zero for a negative test. At the left endpoint extend a negative test backwards to zero at slope $-1$ and jump from zero for a positive test. The two ramps contribute nonnegatively by the same slope inequality for $z$. Smoothing and shrinking as above changes the pairing arbitrarily little for each fixed compact support. This proves (4).

For clarity one can pass directly to a closed-set bound without interchanging particle limits with a countable union. Let $a>0$ be strictly below the infimum on the closed feasible set in question. Cover that set by countably many open neighborhoods each satisfying the local probability bound with cost at least $a$ for sufficiently large $R,N$ in that order. This is possible by (4) and second countability. Include in the list the following auxiliary open events for every integer $j\ge1$. Choose nonnegative smooth translates of a fixed nonzero small bump on $[j+1,j+2]$ and $[-j-2,-j-1]$, slopes of modulus below $1/2$. Use the open events
$$
 \int_{j}^{j+1} Z(t)\,dt>M_j,\qquad
 \int_{-j-1}^{-j} Z(t)\,dt<-M_j .
$$
On the first, $Z\ge M_j-2$ almost everywhere on the right bump and on the second $Z\le -M_j+2$ on the left bump. Taking the right test positive or the left test negative in (3) proves the assertion for large fixed $M_j$, retaining the exact positive factor $U/(U+Qt)$.

Some finite initial list covers the closed set. Otherwise select a sequence of its points avoiding longer and longer initial lists. Avoidance of the auxiliary events eventually bounds $t+z(t)$ on every compact interval, including its marked values, by monotonicity and the bounds on the two outer averages. Diagonal Helly selection gives a limit in the closed set avoiding every open event, a contradiction. A finite union now proves the required upper bound, with arbitrary $a$ below the infimum. Zero cost needs no argument.

## Lower bound including marks

For admissible smooth $d$, (3) and integration on any fixed compact imply simultaneous convergence in tilted probability to $d$ locally in $L^1$ and at all marked points. Under this tilt the log likelihood relative to the original gas divided by $v$ converges in probability to $\beta\int d^2/4$, by the expression for $Y$ and (3). Restricting to the event that this likelihood cost is within any fixed tolerance and undoing the tilt gives the lower bound at $d$.

Finally approximate any finite-action feasible pair by these smooth paths with the prescribed marks converging as well. Use the finite truncation above beyond all marks. In disjoint small intervals around $t_i$ with continuity endpoints, replace the monotone function $t+z(t)$ by the piecewise linear interpolant of its two endpoint values through $(t_i,b_i)$. This preserves monotonicity even for ties, and changes the squared norm of the discrepancy by a vanishing amount since the functions are locally bounded. Subtract $t$, mollify at a sufficiently smaller scale and shrink slightly. The marked values converge by continuity of each interpolant there. This proves the joint lower bound and completes the proof. The unresolved moderate upper bound at arbitrary large inverse temperature is outside this scale.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
