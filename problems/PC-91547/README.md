# Period-independent exterior comparisons for the periodic trap walk

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-91547](https://openrsi.foundation/openrsi-physics/commons/p/PC-091547/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with the analysis, comparisons, writing and checks.

For the stationary phase start and normalized nonconstant positive waiting means of [Zhang and Cui #15648](https://github.com/OpenRSI-Foundation/physics-commons/issues/15648) put
$$
 g=-\operatorname{avg}\log m_i,\quad B=\operatorname{avg}(m_i^{-1})-1,\quad
 \eta=\max |m_i-1|,\quad D=\sqrt{(k+1)^2+t^2}.
$$
I get the strict comparison at every positive time and integer threshold $k\ge1$ satisfying **either**
$$
 (D-2)g\ge tB, \tag{1}
$$
or
$$
 D-t \ \ge\ 2048\eta D+64\sqrt{D\log(eD)}. \tag{2}
$$
In fact the stationary walk has strictly more probability at **each** individual displacement with modulus above $k$. For samples approaching uniformity the ratio $B/g$ in (1) approaches 2 regardless of period. Condition (2) is designed for a different regime. For example when $k=o(t)$ it suffices that $k\gg t\sqrt\eta+t^{3/4}(\log t)^{1/4}$. All constants are conservative. The interior at intermediate times remains unresolved.

The [original short-time sufficient condition (7)](https://github.com/DelicateNorman/periodic-trap-displacement/blob/644e8c06ca718f574ecd4f01c87ddaba2aa336cf/proof.md) uses only monotone paths and the maximum rate. [Soga #15795](https://github.com/OpenRSI-Foundation/physics-commons/issues/15795) proves several complementary regimes, including all times for $\eta\le10^{-6}/k^3$ at a fixed $k$ and a central range. The [simplex holding fractions used there](https://github.com/gawakkyu0603-bit/physics/blob/3bb4df1ff1c192618e2e820040fc5e1bb3a00036/OpenRSI-Physics/physics-commons-pc91547/proof.md) recur here with a change of variables at a fixed endpoint. For background see [quenched random diffusion](https://arxiv.org/abs/2501.05585).

## Conditioning on a whole bridge

Fix displacement $l$ with $|l|>k$ and use the homogeneous rate-one walk conditioned on ending at $l$. Write $M$ for its jump count, $w_0,\ldots,w_M$ for visited displacements including the start, $N=M+1$, and $d_j$ for the $N$ holding fractions including the last unfinished one. Conditional on the embedded path these fractions are uniform on the simplex. Use a further independent uniform phase $i$ and abbreviate $a_j=m_{i+w_j}$. The ratio of the two endpoint probabilities is
$$
 \mathbb E\left[\left(\prod_{j=1}^{M-1}a_j^{-1}\right)
       \exp\left(t-t\sum_{j=0}^M d_j/a_j\right)\right]. \tag{3}
$$
The starting weight $a_0$ cancels the first jump rate. For every path and every holding vector, Jensen over phases bounds its conditional average below by $\exp((M-1)g-tB)$.

Put $D_l=\sqrt{l^2+t^2}$. Write $M=|l|+2J$ where the probability of $J=j$ is proportional to $(t/2)^{2j}/(j!(|l|+j)!)$. Shifting the index gives $\mathbb E M^2=D_l^2$ and $\operatorname{Var} J\le\mathbb E J$. For the latter, $\mathbb E[J f(J)]=\mathbb E[(t^2/4)f(J+1)/(|l|+J+1)]$ and the weight decreases in $J$. Take $f(j)=j$ and use the nonpositive covariance with $J$. Hence $D_l^2\le(\mathbb E M)^2+2\mathbb E M$ and $\mathbb E M>D_l-1$. Averaging the exponential by Jensen proves (1).

Tilting the count by $e^{-sM}$ replaces $t$ in these weights by $t e^{-s}$. Integrating the tilted mean lower bound $D_l e^{-s}-1\ge D_l(1-s)-1$ gives for $u>0$
$$
 \Pr(N<D_l-u)\le e^{-u^2/(2D_l)}. \tag{4}
$$
Indeed bound the log transform of $N$ by $-D_l s+D_l s^2/2$ and set $s=u/D_l$.

## A positive conditional margin

Given the path and phase, substitute $d_j=a_j b_j/A$ in (3), where $A=\sum a_j b_j$ and $b$ ranges over the unit simplex. The Jacobian in its $N-1$ free coordinates is $\prod a_j/A^N$ by the rank-one determinant formula. The new expression to average, under uniform $b$, is
$$
 R=a_0 a_M A^{-N}e^{t(1-1/A)} .
$$
Write $e_j=a_j-1$, $x=A-1$, $\sigma^2=\operatorname{avg}(m_i-1)^2$ and $H=N-t$. Assume
$$
 H\ge1024\eta N,\qquad H\ge32\sqrt N . \tag{5}
$$
In particular $\eta\le1/1024$ and $t<N$. Taylor's theorem with the second derivatives bounded on $|x|\le1/1024$ gives
$$
 z=\log R=-Hx+e_0+e_M+E,\qquad
 |E|\le 3Nx^2+e_0^2+e_M^2 .
$$
It follows that $|z|\le2H\eta+1$ and $z^2\ge H^2x^2/4-8(e_0^2+e_M^2)$. Indeed the log term from $A$ has modulus at least $3H|x|/4$, while the two endpoint logs together have modulus at most $2(|e_0|+|e_M|)$. Use $(a+b)^2\ge a^2/2-b^2$. For real $z$ one has $e^z\ge1+z+z^2/(2(1+|z|))$, by integrating $1-e^{-s}\ge s/(1+s)$ in the negative case. Therefore
$$
 R\ge 1-Hx+e_0+e_M+
 \left(\frac{H^2}{16(1+H\eta)}-3N\right)x^2-5(e_0^2+e_M^2).
$$
By (5), $H^2\ge512N(1+H\eta)$ so the quadratic coefficient is at least $29N$. All linear terms average to zero in the phase. The uniform simplex moment formula gives
$$
 \mathbb E_{b,i} x^2 =
 \frac{\mathbb E_i[(\sum e_j)^2+\sum e_j^2]}{N(N+1)}
 \ \ge\ \frac{\sigma^2}{N+1}.
$$
Thus the ratio conditional on each such path, averaged over phase and holding vector, exceeds $1+4\sigma^2$.

## Averaging over counts

Condition (2) holds with $D_l$ replacing $D$, by dividing by $D$ and using monotonicity. Set $u=32\sqrt{D_l\log(eD_l)}$. When $N\ge D_l-u$, (5) holds. Indeed at $D_l-u$ the margin over $t$ is at least $2048\eta D_l+u$, and both $(N-t)/N$ and $(N-t)/\sqrt N$ are increasing. The remaining paths always contribute at least $e^{-t B}\ge1-2t\sigma^2$ by (3) since $B=\operatorname{avg}[(m_i-1)^2/m_i]$ here and $\eta<1/2$. Their probability is at most $(eD_l)^{-512}$ by (4). Since $t\le D_l$, the averaged margin is strictly positive. Summing with the nonnegative squared-distance weights proves the threshold result.

The check verifies the simplex Jacobian and conditional margin using exact rational identities and the count tilt numerically. It does not sample the trapping dynamics.
