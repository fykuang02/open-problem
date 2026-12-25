# The symmetric energy current of the Haldane–Shastry chain

**Partial result for [PC-2168](https://openrsi.foundation/openrsi-physics/commons/p/PC-002168/).** For the energy charge, half of each pair energy at each endpoint gives a bulk continuity current convergent in operator norm at every cut. Its spatial sum is the rational three-cycle invariant with coefficient $3J^2/8$ in the oriented convention below. I prove conservation as an identity of summable interactions and give exactly commuting periodic representatives with this bulk limit. This addresses a scalar charge beyond the known total spin. The higher hierarchy remains open.

## Keeping the cancellation at a cut

Let $P_{ab}$ exchange sites. In the infinite chain drop scalar constants and write
$$
 H=\sum_{a<b}h_{ab}P_{ab},\qquad
 h_{ab}=\frac{J}{2(a-b)^2},\qquad
 q_a=\tfrac12\sum_{b\ne a} h_{ab}P_{ab}.
$$
This has the required normalization by $P_{ab}=2\mathbf S_a\cdot\mathbf S_b+I/2$. The notation for total operators on the line always means a translation sum of densities. The trigonometric ring density converges locally in norm by the inverse-square bound in shortest distance.

For $a<b<c$ put $x=b-a$, $y=c-b$, $A=h_{ab}$, $B=h_{bc}$, $C=h_{ca}$ and
$$
 U_{abc}=[P_{ab},P_{bc}]=(abc)-(acb).
$$
Products of permutations act rightmost first. The two cyclic shifts give the same commutator. In the time derivative $\mathrm i[H,q_a]$ this triple contributes $\mathrm i B(C-A)U_{abc}/2$. In $\dot q_c$ it contributes $\mathrm i A(B-C)U_{abc}/2$, and the three derivatives sum to zero. Assign to $j_s$, crossing from $s-1$ to $s$, the contribution
$$
 \frac{\mathrm i U_{abc}}2
 \begin{cases}
 B(A-C),&a<s\le b,\\
 A(B-C),&b<s\le c,\\
 0,&\text{otherwise}.
 \end{cases}
$$
Then $\dot q_s=j_s-j_{s+1}$ term by term. Both scalar differences in the flux are positive. Summing over positions of the cut relative to the triple gives
$$
 \frac{x B(A-C)+y A(B-C)}{2}
 =\frac{J^2}{8}\frac{(x+y)^3-x^3-y^3}{x^2y^2(x+y)^2}
 =\frac{3J^2}{8xy(x+y)}.
$$
For each fixed cut the same multiplicities $x,y$ count possible translations. The sum of norms is finite since $\|U\|\le2$ and summing over $x+y=r$ gives $2\sum_{s<r}s^{-1}/r^2$ for the kernel at each $r$. This proves norm convergence without invoking a formal current as a commutator with an unbounded position moment. It justifies rearrangement of the translation sum into
$$
 \mathcal J_E=\frac{3\mathrm i J^2}{8}
       \sum_{a<b<c}\frac{U_{abc}}{(b-a)(c-b)(c-a)} .                    \tag{1}
$$

## Conservation on the ring and on the line

Let $s(u)=\sin(\theta u)/\theta$, $\theta=\pi/L$ on the ring, and $s(u)=u$ on the line. Replace each distance in (1) by $s$ of that distance, and use $h_{ab}=J/(2s(a-b)^2)$ in $H$. The coefficient of a directed cycle $(abc)$, apart from the common prefactor, is
$$
 T_{abc}=1/[s(a-b)s(b-c)s(c-a)].
$$
It is invariant under cyclic shifts and changes sign under reversal, and is independent of ring lifts because shifting one label by $L$ flips two signs. Each directed cycle is counted once.

It suffices to work in the permutation algebra. A transposition disjoint from a three-cycle commutes. Overlap in two sites gives a transposition. For a specified resulting transposition $(ab)$, reflection $r\mapsto a+b-r$ leaves that element fixed, preserves $H$, and flips the sign of the cycle sum. Hence its coefficient in the commutator vanishes.

Overlap in one site produces a four-cycle. For the specified directed cycle $(abcd)$, isolating $a$ as the new site gives a contribution proportional to
$(s(a-b)^{-2}-s(a-d)^{-2})T_{bcd}$.
Indeed the positive product uses $(ab)(bcd)$ and the reversed multiplication uses $(bcd)(ad)$. Sum this expression over the four cyclic positions of the new site. Divide by the nonzero common factor
$[s(a-b)s(b-c)s(c-d)s(d-a)]^{-1}$.
Writing $u=a-b$, $v=d-a$, each resulting term is
$$
 \frac{s(v)^2-s(u)^2}{s(u)s(v)s(u+v)}
 =\frac{s(v-u)}{s(u)s(v)}
 =\frac{s'(u)}{s(u)}-\frac{s'(v)}{s(v)} .
$$
The sum telescopes, proving exact commutation. On the line the interaction commutator per site is absolutely summable since the two kernels have finite total weight per site and the support cardinalities are two and three. Thus reflection and regrouping are valid in that setting too.

For the periodic limit assign a triple to a starting vertex immediately after its largest circular gap, splitting ties equally. In the positive orientation let $x,y$ be the next two gaps. Then $x+y\le2L/3$, so the ring kernel is bounded by a fixed multiple of $1/[xy(x+y)]$ by the lower bound on $\sin u/u$ for $0\le u\le2\pi/3$. Each fixed $x,y$ eventually occurs with unit weight and the ring coefficient tends to its rational value. Dominated convergence therefore holds in the sum of norms per anchored site after unwrapping these triples. These commuting representatives are for the **bulk total current**. No equality with a particular prescription for current winding at finite $L$ is required.

## Prior work and reproduction

[Bulchandani and Ha](https://arxiv.org/abs/2407.08727) motivate the question from ballistic hydrodynamics. [Anand et al., SM2](https://arxiv.org/abs/2602.15933) derive energy currents for long-range chains. [Talstra and Haldane, Eq. (27)](https://arxiv.org/abs/cond-mat/9411065) exhibit the three-cycle structure in the hierarchy. I make no claim to a new invariant. The point here is to identify the norm-convergent cut current with that cycle kernel after summing, with a direct proof of the cancellation and the bulk limit.

Run **python -I -B -X utf8 check.py** with NumPy. The [checks](output.txt) cover 225 rational flux coefficients and compare the two matrix products on rings of four through eight sites.
