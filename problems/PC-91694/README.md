# PC-91694 · Four circuits are necessary and sufficient on the exceptional even subsequence

## Result

Use the unhalved diamond norm of [Xiaotian Li's formulation](https://github.com/OpenRSI-Foundation/physics-commons/issues/16476). Let $e_n^{(3)}$ denote the best error with at most three circuits of the same allowed type. Along $n\equiv 2\pmod 4$ I obtain
$$
 \frac{n^4 e_n}{2\pi^2}=C+O(1/n),\qquad
 0.3892894<C<0.3892897,\qquad
 \liminf\frac{n^4 e_n^{(3)}}{2\pi^2}>C. \tag{1}
$$
For **all sufficiently large** $n$ on this subsequence, two conjugate pairs attain the unrestricted optimum. Thus the minimum number of circuits is exactly four, even against arbitrary nonscalar competitors. The proof gives no explicit onset. I also give an exact convex reduction for this range.

[Denis Titov, #18121](https://github.com/OpenRSI-Foundation/physics-commons/issues/18121) already proposes a solution for every size. His [proof, §§2–7](https://github.com/DTitovAI/physics-commons-research/blob/93e79d168c613b91a0064189eecc6e3d730b9dc2/pc-91694/proof.md) supplies the determinant rows, cosine minimax, six-sector reduction and numerical evidence for two lifts. It gives a finite algebraic formula on this subsequence, a 14-circuit upper bound for $n\ge14$ there, and a strict comparison with conjugate scalar pairs at six. I use his methods and lift choices. The new steps are a limiting four-variable quadratic problem, the exclusion of all competing lifts for large sizes, and a rigidity argument for the circuit count. Sector Bell witnesses have earlier precedent in [Kurganskiy](https://arxiv.org/abs/2612.39981).

## 1. Six angles and the reduced convex problem

Write $d_q=\binom nq$ and $W=V^\dagger U$ for the relative unitary of a circuit. A root angle satisfies $\det W_q=\exp(i d_q\theta_q)$. Use scaled coordinates $x_q=n^2\theta_q/\pi$ in order $0,1,2,n,n-1,n-2$. For convenience write the last three as $x'_0,x'_1,x'_2$. Put
$$
 A=(n-1)(n-2)/2,\quad B=n(n-2),\quad J=n(n-1)/2.
$$
Define three real linear forms
$$
 D_n=(1-2/n)(x_0-x'_0)-(x_1-x'_1),\qquad
 F_n=(Ax_0-Bx_1+Jx_2-x'_0)/n^2,\qquad G_n=F_n(x',x).
$$
The constraints are
$$
 D_n\in2n\mathbb Z,\qquad F_n\in2\mathbb Z+1,\qquad G_n\in2\mathbb Z. \tag{2}
$$
All three forms vanish on a common constant.

For clarity, a two-site gate's logarithm averaged over sector $q$ is quadratic in $q$, by counting its four local patterns. Hence the circuit determinants are $\exp(i d_q P(q))$ for one quadratic $P$. Interpolating at $0,1,n$ and accounting for the sign flip gives the rows of Titov §2,
$$
 (q-1)\binom{n-1}q\theta_0-n\binom{n-2}{q-1}\theta_1
 +d_q\theta_q-\binom{n-2}{q-2}\theta_n
 \equiv\binom{n-2}{q-2}\pi\pmod{2\pi}.
$$
The rows at $n-1,2,n-2$ divided by $\pi$ are $D_n/n,F_n,G_n+(n-2)D_n/n$. Their respective parities are even, odd and even. Conversely these are the only constraints on the six roots. Solve all omitted rows separately with $|\theta_q|\le\pi/d_q$. A phase $\exp(iP(Q))$ implements the desired determinants. Independent special unitaries in the sectors give the scalar corrections $W_q=e^{i\theta_q}I$, by [Marvian](https://arxiv.org/abs/2302.12466) or Titov's explicit spectator pattern construction in §2. Negating all roots is also feasible.

Define a scaled cosine loss and two compact convex branches
$$
 h_n(s)=\frac{2n^4}{\pi^2}\big(1-\cos(\pi s/n^2)\big),\qquad
 B_{n,g}=\{x\mid D_n=0,\ F_n=1,\ G_n=g,\ |x_i|\le n^2/2\},\quad g=0,2.
$$
Here and below $i$ ranges over all six entries. Put
$$
 C_n=\max_{p\in\Delta_6}\ \min_{g=0,2}\ \min_{x\in B_{n,g}} \sum_i p_i h_n(x_i). \tag{3}
$$
Both branches are nonempty for large $n$ by independence of the limiting rows. Equivalently minimize the largest coordinate of a mixed loss vector on these branches. This is finite-dimensional minimax on the compact convex hull of the loss vectors. Since $h_n$ is convex in the box, replacing a conditional mixture in each branch by its mean point never increases any loss. Thus the minimum uses at most two points. The objective may also be written using convex perspectives of $h_n$ with the two branch masses.

I will show that eventually
$$
 e_n=2\left[1-\left(1-\frac{\pi^2 C_n}{2 n^4}\right)^2\right]. \tag{4}
$$

## 2. Limiting problem and dual rigidity

Replace $D_n,F_n,G_n$ by their limits $D,F,G$, drop the box and replace $h_n(s)$ by $s^2$ in (3). In particular $2F=x_0-2x_1+x_2$ and $2G$ is its reflection. Denote the resulting maximum by $C$. For each dual weight vector the inner minima exist by linear least squares, even at zero weights. The maximum exists by upper semicontinuity.

On $D=0$ write
$$
 x=(z+u,z-b,c,z+b,z-u,d).
$$
Setting $U=u-z/3$, $H=b-z/3$ gives
$$
 U+2H+c=2F,\qquad 2U+H+d=2G. \tag{5}
$$
The replacement of $x$ by $(U,-H,c,H,-U,d)$ keeps both rows. It averages signed pairs since $U=(x_0-2x'_1)/3$ and $H=(x'_0-2x_1)/3$.

Let $a,b_*,c_*,d_*$ be nonnegative weights summing to one in the four coordinates $(U,H,c,d)$. For brevity call the vector $w$. The same constant is
$$
 C=\max_w \min_{g=0,2} \min_{(5):\,F=1,G=g}
 (aU^2+b_*H^2+c_*c^2+d_*d^2). \tag{6}
$$
Indeed restricting to $z=0$ bounds each six-weight value above by its grouped four-weight value. Splitting the groups into six weights $(a/3,2b_*/3,c_*,b_*/3,2a/3,d_*)$ attains that value by convexity of the squares under the signed averages.

Here are reproducible bounds on (6). For strictly positive $w$ let $M$ be the two by four matrix in (5), $J_w=M\operatorname{diag}(1/w)M^T$. The minimum at $F=f,G=g$ is
$$
 L_w(f,g)=4(f,g)J_w^{-1}(f,g)^T.
$$
Take $10^8 w=(12314968,43179116,28667003,15838913)$ for the lower bound. For the upper bound take $10^8(U,H)=(-2438437,67269948)$ at $g=0$ and $(158055444,21496038)$ at $g=2$, with $f=1$ and the last two coordinates solved from (5). Mix with first probability $84436999/10^8$. The larger of the four mean squares bounds (6) above. [Exact rational arithmetic](check.py) verifies the interval in (1).

Every maximizing $w$ is strictly positive. Indeed if $a=0$ the $g=2$ branch uses only $U$. If $c_*=0$ the $g=0$ branch uses only $c$. If $b_*=0$ take $g=0$, $U=-1/3,c=1/3,d=-1/3,H=1$. If $d_*=0$ take $g=0$, $U=H=c=1/2$ and solve for $d$. Each upper bound contradicts $C>1/4$.

At every such maximum both branches tie. Otherwise mix the weights slightly towards weights that give a higher value on the uniquely active branch. The minimum on each branch is concave in the weights, so the strict inactive gap persists and the value increases. The required higher value is at least $4/9$ for $g=0$, by $2F-G=3H/2+c-d/2$ using absolute coefficients normalized to sum one and weighted Cauchy–Schwarz. For $g=2$ use $2G=2U+H+d$ to get at least one. The tie implies
$$
 L_w(f,g)=\alpha f^2+\beta(f-g)^2,\qquad \alpha,\beta>0,\qquad\alpha+\beta=C. \tag{7}
$$
Indeed equality at $(1,0),(1,2)$ fixes the cross term and positive definiteness gives the signs. For odd $f$ and even $g$ the minimum equals $C$ only at $(1,0),(1,2)$ and their simultaneous negatives.

We will need the same rigidity for **every** optimal six-weight vector. Its grouping must maximize (6). For either branch its least-squares minimizer on $z=0$ has cost exactly $C$, hence must be stationary also on varying $z$ with $U,H,c,d$ fixed. The derivative divided by $2/3$ is
$$
 (4p_0-2p'_1)U+(4p'_0-2p_1)H.
$$
The two minimizing $(U,H)$ are linearly independent: the first two columns of $M$ are independent and the solution map is $\operatorname{diag}(1/w)M^TJ_w^{-1}(2f,2g)^T$. This forces the precise split above. Thus all six weights are positive, and (7) applies to the full six-coordinate minimum at every lift.

## 3. Stability and exact exclusion of other lifts

On bounded sets $h_n(s)=s^2+O(n^{-4})$, and on $|s|\le n^2$ it is at least $4s^2/\pi^2$. A bounded vector satisfying one of the limiting branch systems can be moved by $O(1/n)$ to the corresponding exact system, and conversely. This follows by correcting three entries using any fixed nonsingular limiting minor, since the coefficients converge at that rate.

Along any converging subsequence of maximizers $p_n$ in (3), testing with corrected fixed vectors gives $\limsup C_n$ at most the limiting vector's objective in the limiting problem. Conversely a fixed optimal six-weight $p$ for the limit has strictly positive entries. Its bounded test costs and the quadratic lower bound force its finite-$n$ minimizing vectors to stay bounded. Correcting back gives $\liminf C_n\ge C$. Thus $C_n\to C$ and every cluster point of the maximizing weights is optimal. By compactness all their entries stay bounded below by a common positive number for large $n$. In this region the minimizing vectors of both problems stay uniformly bounded by the same test argument. Correcting in both directions gives $C_n=C+O(1/n)$.

Suppose infinitely often a feasible vector (2) in principal coordinates $|x_i|\le n^2$ has weighted cost strictly below $C_n$ at $p_n$. The preceding lower bound on the weights implies it stays bounded. Therefore $D_n=0$ eventually. Along a subsequence the other two integer lifts are fixed and the vectors and weights converge. By (7) the only possible lifts are precisely the two tested pairs or their negatives. Boundedness puts these in the half-box eventually, after possible simultaneous negation. This contradicts (3). Hence $p_n$ certifies the same bound over **all** principal roots.

For completeness, put $r=1-\pi^2 C_n/(2n^4)$. A sector Bell input with probabilities $p_n$ has overlap $\sum p_{n,q}\operatorname{tr}W_q/d_q$ with its image. Rotate the circuit by a common phase to make this real nonnegative. For each determinant the real normalized trace is bounded above by the cosine of the closest root angle. Indeed varying eigenangle pairs at fixed sum gives equal sines at a maximum. If one cosine is nonpositive the sum is at most $d_q-2\le d_q\cos(\pi/d_q)$ for $d_q\ge2$. Otherwise the angles coincide modulo $2\pi$. Dimension one is immediate. The root bound therefore puts the overlap at most $r$. Projecting back onto the input proves error at least $2(1-r^2)$ for any mixture.

For the upper bound use the two points from (3), completed on the omitted sectors and paired equally with their negatives. Omitted dimensions are at least $\binom n3$, so $1-\cos(\pi/d_q)=O(n^{-6})$ there. Every coordinate has mean cosine at least $r$ eventually. For any pure input with sector probabilities $s_i$ including any reference, subtract the actual output from the target after undoing $V$. In the normalized sector components this matrix is
$$
 \operatorname{diag}(\sqrt s)\,(\mathbf1\mathbf1^T-K)\,\operatorname{diag}(\sqrt s),
 \qquad K_{ij}=\mathbb E\cos(\theta_i-\theta_j).
$$
It has trace zero, at most one positive eigenvalue and nonnegative entries. A nonnegative unit vector $v$ attains its largest Rayleigh quotient. For $y_i=v_i\sqrt{s_i}$ one has $\sum y_i\le1$ and $y^TKy=\mathbb E|\sum y_i e^{i\theta_i}|^2\ge r^2(\sum y_i)^2$. Hence the trace norm is at most $2(1-r^2)$. Convexity covers mixed inputs. This proves (4) and the first part of (1), reproducing the channel argument of Titov §3 for the reduced optimization.

## 4. Why three arbitrary circuits cannot match the leading constant

Suppose a sequence with at most three circuits attains scaled error tending to $C$. Pass to convergent probabilities and call a branch heavy if its limiting probability is positive. Here a branch means one actual circuit. Write $p_j$ for its possibly size-dependent probability.

For any unit input $\psi$ after undoing the target, the failed projection probability is at most half the diamond error. Thus every individual circuit satisfies
$$
 p_j(1-|\langle\psi,W_j\psi\rangle|^2)=O(n^{-4}).
$$
Taking equal superpositions of pairs of eigenvectors bounds every pairwise eigenvalue distance by $O(n^{-2}/\sqrt{p_j})$. Rotate each circuit by its charge-zero eigenvalue inverse. For heavy circuits all eigenangles now have size $O(n^{-2})$. Let $x^{(j)}$ be the six scaled sector **mean eigenangles**, valid determinant roots, and pass to limits $X^{(j)}$. These have $X^{(j)}_0=0$, $D=0$, and odd/even lifts $f_j,g_j$ by (2).

The heavy limits obey $\sum_{\rm heavy} p_j^\infty X^{(j)}=0$. Indeed use an equal superposition of the charge-zero state and the normalized sector Bell vector at each other charge. The output coherence gives $\sum_j p_j(\operatorname{tr}W_{j,q}/d_q-1)=O(n^{-4})$ by the trace norm bound. Vanishing-probability circuits contribute at most $O(n^{-2}\sqrt{p_j})$ each, even if their individual angles are large. Taking imaginary parts on the heavy circuits and scaling proves the assertion.

Fix an optimal six-weight vector $p$ of the limiting problem. A Bell input with these weights tests the variance of scaled eigenangles in each heavy circuit: Taylor expansion of $1-|\mathbb E e^{i\theta}|^2$ gives $\pi^2 n^{-4}$ times that variance up to $o(n^{-4})$. Here the average chooses a sector with weights $p$ and an eigenangle uniformly within it. By conditional variance the limit inferior of the scaled loss for each heavy circuit is at least
$$
 \min_z \sum_i p_i (X^{(j)}_i-z)^2\ \ge\ L_w(f_j,g_j)\ \ge\ C .
$$
The first inequality holds because subtracting a constant preserves the rows. All other projection losses are nonnegative. Equality of the overall leading constant thus forces equality throughout on **each** heavy circuit. Each limiting vector, modulo a constant, is the unique minimum-cost vector at a signed lift $(1,0)$ or $(1,2)$ by positive weights and (7).

The zero weighted mean of the limiting vectors implies a zero weighted mean of the lift pairs. The two unsigned pairs are linearly independent. Hence every represented pair requires both signs. With at most three heavy circuits there can be only one unsigned pair. Then all heavy sector means are the same up to sign and constant. Let their common range be $2t$. Center at the midpoint. If $|g|=2$ the identity $2G=x'_0-2x'_1+x'_2$ implies $t\ge1$. If $g=0$, (5) gives $2=|3H/2+c-d/2|\le3t$, because the signed averages also have modulus at most $t$. In either case a Bell test equally supported on the two extreme sectors has scaled variance at least $4/9$ on every heavy circuit. The failed projection bound contradicts $C<4/9$. This rules out any sequence approaching $C$ with three circuits and proves the strict liminf in (1).

The argument is asymptotic, with no claim on the smallest exceptional even size needing four circuits. It does not treat general targets or localities.

## Research record

[PC-91694](https://openrsi.foundation/openrsi-physics/commons/p/PC-091694/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The program certifies both endpoints for the asymptotic constant with exact rational arithmetic. The circuit count and large-size exclusion of other lifts use the proof.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
