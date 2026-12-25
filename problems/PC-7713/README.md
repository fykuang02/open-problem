# A size-independent exponential bound on all two-layer contributions to the window-only error

**Partial result for [PC-7713](https://openrsi.foundation/openrsi-physics/commons/p/PC-007713/).** Regard each brickwork layer as one independent random variable. Put $Z=h_w-F_1$ for precisely the window-only projection after two-layer blocks. For $w\ge6$ I get
$$
 \mathbb E Z=0,\qquad
 \mathbb E[Z\mid U_i]=0,\qquad
 \sum_{i<j}\mathbb E|\mathbb E[Z\mid U_i,U_j]|^2
 \le C(4/5)^w .                                                       \tag{1}
$$
Here $C$ is absolute, independent of the chain length and depth, including at the front. These conditional expectations are mutually orthogonal in the independent-layer decomposition because their lower marginals vanish. Thus (1) controls the **sum** of the entire second-order error variance, allowing all functions of a pair of layers. The remaining variance, involving three or more layers, is open.

The [window propagation paper of Lewis et al.](https://arxiv.org/abs/2611.24640) motivates the window-only problem and studies a combined cutoff. The proof below uses the orthogonal projection in the question. In particular clipping a classical word without the subtraction terms below would be a different estimator.

## Two directions of propagation

Number layers in backward Heisenberg propagation order. Use normalized two-copy Hilbert–Schmidt inner products. Let $I$ be the local identity and $S$ the local swap. Use letters $0=I$, $1=S/2$ in forward propagation, and $0'=I/4$, $1'=S/2$ in the dual propagation. A dual word pairs with a forward word by $4^n$ times their inner product. Each site contributes 1 except for $(0',1)$ which gives $1/4$. The forward input is identity except for $B\otimes B$ on the last site. The dual input is all $1'$ with the first site multiplied by $M\otimes M$. This gives exactly the question's final contraction.

Let $W$ be the span of words $0^a1^{n-a}$, called walls. The primed walls span the same space. A Haar-averaged bond is the orthogonal twirl onto the identity and the bond swap, by the symmetric and antisymmetric decomposition of two copies. Solving the two-by-two Gram system shows it fixes equal pairs and sends either mixed pair to $00,11$ with weights $1/5,4/5$. For the primed alphabet these weights are $4/5,1/5$. Thus an averaged bond preserves $W$ and its orthogonal complement. So does the window projection $P$ since it fixes $W$.

On the first averaged bond touching the forward seed the result there is $-00/15+16(11)/15$, with $00,11$ denoting words. On the dual side it is $-1'1'/15+16(0'0')/15$. Before that touch the corresponding seed is unchanged and lies in every window space of width at least one. Thereafter all averaged propagations on either side are in $W$. Thus all projections are redundant for the mean. Conditioning on one layer, projections before it are redundant from the forward end and those after it from the dual end. This proves the first two assertions.

## The norm for a single reversed interface

A word with just one $10$ has the form
$$
 x=0^a1^b0^c1^e,\qquad b,c\ge1 .
$$
Work modulo $W$ and assign this word weight $2^c$. Words form a basis in the local two-letter tensor space, so the weighted sum of absolute coefficients on the non-wall words defines a quotient norm there.

First, an averaged full layer never creates an additional reversal. An active $10$ moves one step left or right or disappears. On surviving words its contribution to $c$ is $+1$ with probability $1/5$ and $-1$ with probability $4/5$. At the right $01$ bounding the zero run, if present and active, the same weights hold for its contribution to $c$. The leftmost $01$ only changes the preceding run or removes the reversal. The active pairs are disjoint. Choices killing the reversal have zero quotient cost. Consequently an active reversal costs a factor at most
$(1/5)2+(4/5)/2=4/5$,
and an inactive one costs at most 1. Once active, the surviving reversal is active at the next layer because the matching alternates.

Second, the projection $P$ is nonexpanding for this quotient norm and never moves a surviving $10$. To see its exact action, split at the first $1$, at position $a+1$, by
$$
 1=(1-\tfrac14\,0)+\tfrac14\,0
$$
in letter notation. The parenthesis is orthogonal to $0$. In the component with first nonidentity there the window subspace allows the next $w-1$ sites freely, and requires swap thereafter. Indeed decomposing every permitted window according to its first nonidentity gives this orthogonal direct sum, and each summand is an allowed window itself. Projection of either tail letter onto the swap line gives $1$ in our alphabet. Thus the first part clips the tail after $a+w$ to all ones, subtracting one quarter of the same clipped word with the marked site set to zero. Add one quarter of $P$ applied recursively to the original word with that site set to zero.

If $b+c\le w$ there is no change. Otherwise, for $b\ge w$ both clipped terms are walls. For $b<w$ each clipped term has at most $w-b\le c-1$ remaining zeros in its inner run. Recursion reduces $b$ by one or reaches a wall. Induction bounds the cost divided by $2^c$ in the overflow case by
$$
 (1+1/4)/2+1/4=7/8.
$$
Each surviving reversal is still at the original bond $a+b$. This gives a factor at most $(4/5)^{s-1}$ over $s\ge1$ consecutive averaged layers with any subset of intermediate projections. It holds for the unprojected dynamics too.

## Controlling the omitted wall part

Let $\Pi$ project orthogonally onto $W$. On these words the same recursion at width one gives
$$
 \Pi x=D_a+4^{-b}(D_{a+b+c}-D_{a+b}),\qquad D_j=0^j1^{n-j}.
$$
Indeed the width-one projection restricted to this alphabet has image $W$ and is orthogonal. Thus $\Pi x$ has coefficient sum in absolute value at most $3/2$. The difference between a projected and unprojected evolution starting from the same vector lies in $W^\perp$, since each projection error is orthogonal to $W$ and each intervening twirl preserves that complement. A difference supported in the wall and single-reversal span can therefore be reconstructed by replacing each quotient word by $x-\Pi x$. Pairing it with any primed wall modified at just one bond by a centered unitary conjugation costs at most an absolute constant times its quotient norm. Away from that bond each normalized site pairing is at most one. On the two sites use Cauchy–Schwarz in fixed dimension. This also holds for a dual seed modified on its first bond.

## Two exposed layers and summation

For $i<j$ center both layer channels by subtracting their independent means. By the zero- and one-layer identities the resulting bilinear difference equals $\mathbb E[Z\mid U_i,U_j]$. Exterior projections are redundant as before. On the incoming forward wall a centered layer acts only on its crossing gate, if active, since all other pairs are fixed by every realization. Likewise the dual wall at $j$. An untouched initial seed can only use its incident gate. Thus each centered layer is a sum of single-gate centered contributions on disjoint gates with deterministic coefficients from the exterior walks.

For a given pair of active gates put $s=j-i-1$. Immediately after the first centered gate the disturbance occupies at most two sites between uniform exteriors. Each averaged layer enlarges that interval by at most one on either side. If $2+2s\le w$ all intervening projections are exact. Otherwise the first two averaged layers are still exact for $w\ge6$. After those two layers the result is a combination of wall and single-reversal words with bounded total absolute coefficient, uniformly in the gate. Here are the details of that last fact.

* If both sites of the marked gate are matched in the next layer, the two adjacent twirls produce two constant pairs with arbitrary letters, surrounded by zeroes on the left and ones on the right. There is at most one reversal. This property persists at the second twirl.
* If the gate touches an open edge, the first twirl can leave one exposed end site. The next matching covers it, producing at most two variable constant pairs at that edge and the fixed exterior. For $n\le w$ the error is identically zero, so short-chain degeneracies do not enter.
* All coefficients here are bounded by a universal constant because only a bounded number of sites are involved, unitary conjugation is isometric, and the two-letter basis has a fixed invertible Gram matrix. The initial weight is at most $2^6$ per word.

The contraction and reconstruction bounds now give absolute error at most $C_0(4/5)^s$ per gate pair, before the exterior coefficients, absorbing the fixed startup cost. Projections may occur at either end of the intervening segment.

Let $a_i(g)$ be the forward coefficient of an active wall crossing gate $g$ in layer $i$, or the unit coefficient at the first seed touch. Then
$$
 \sum_g |a_i(g)|^2\le C_1/\sqrt{i}.
$$
After the seed touch the nonconstant wall is a nearest-neighbour biased walk killed at either homogeneous word. Its bond is active at every following layer, starting at the adjacent bond of the next matching. The unconstrained binomial walk bounds its point masses and its total mass is at most $16/15$. The maximal binomial mass after $l$ moves is $O((1+l)^{-1/2})$, for example by Fourier inversion integrating $|1/5+4e^{it}/5|^l$ and using $1-\cos t\ge2t^2/\pi^2$ on $[-\pi,\pi]$. The possible initial idle layer changes only the absolute constant. Dual coefficients have the bound $C_1/\sqrt{d-j+1}$ by reflection with the primed rule, where $d$ is depth.

Distinct gate pairs are orthogonal in expectation by independence and centering in each marked gate. Squaring and summing for fixed $s$ therefore costs at most
$$
 C_2(4/5)^{2s}
 \sum_{i=1}^{d-s-1}\frac1{\sqrt{i(d-s-i)}}
 \le C_3(4/5)^{2s}.
$$
The sum is uniformly bounded by splitting at its midpoint. Only $s>(w-2)/2$ contribute, so the geometric tail proves (1).

## Checks and limitation

Run **python -I -B -X utf8 check.py** with NumPy. The [checks](output.txt) enumerate the quotient contractions with rational weights through nine sites, and compare the clipping recursion against the dense Gram orthogonality equations at six sites. They test the local steps only. A third exposed layer can act on the intervening disturbance and renew or multiply reversed interfaces. Equation (1) gives no bound on that higher-order remainder.
