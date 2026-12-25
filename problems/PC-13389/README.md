# A four-layer entropy deficit from a diamond of permutations

**[PC-13389](https://openrsi.foundation/openrsi-physics/commons/p/PC-013389/) · Partial result.** Write $r_q=\limsup_t \mathbb E S_1(t)/t$ in nats per layer. I obtain an explicit improvement of the one-gate Choi entropy bound at **every fixed $q\ge2$**, and
$$
 \liminf_{q\to\infty}(\log q-r_q)\ \ge\
 \frac14\left(1+\int_0^1(2u-u^2)\,t_0(u)\,du\right)
 >\frac{119}{384}.
 \tag{1}
$$
Here $t_0$ is the inverse on $(0,1)$ of the decreasing function $t\mapsto \mathbb E[X/(X+t)]$, where $X$ is the product of two independent variables of density $\sqrt{(4-x)/x}/(2\pi)$ on $(0,4)$. At $q=2$ the finite-order bound below gives $r_2/\log 2<0.77565$. The existence and value of the long-time limit remain open in this argument.

[Qian and Yu, issue 4805](https://github.com/OpenRSI-Foundation/physics-commons/issues/4805) and their [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/2071c50f90cda5dd318b3d6e55e7808f1b8e28ce/problems/PC-013389-operator-blocks/README.md) introduce the composable Choi upper bound and evaluate a single crossing, giving an asymptotic deficit of at least $1/4$. The work here is the strict quantitative improvement using two successive crossings, and the limiting spectral law of this block. It does not compare favorably by construction with the infimum over *all* blocks, a quantity still to be evaluated.

## 1. The three Gram matrices

For a four-layer block the expectation of its normalized Choi entropy across the spatial cut bounds $4r_q$ from above. To recall the composition argument, Bell measurements of an input against the local references of the new Choi vector simulate the block with independent local input Pauli rotations determined by the outcomes. Outcomes are uniform since the Choi input marginal is maximally mixed. Measuring within either side cannot increase average pure-state entanglement. Independent fresh Haar gates absorb the rotations by right invariance on each first site contact. Iterating from a product state and discarding a bounded final layer cost proves the bound. All calculations can be made on a long finite interval, taking system size to infinity separately for each finite depth.

There are two crossing gates. Side unitaries before the first and after the last are irrelevant to the Choi spectrum. Between crossings, only the two neighbors of the cut are needed, since the remaining gates are disjoint from the crossings and can be moved to the ends. Keep the resulting four-site unitary, consisting of a bottom crossing, a left and right bridge, and a top crossing. Reshape each gate's two left legs into a row and its two right legs into a column. Let the four $q^2$ by $q^2$ matrices be $B,L,R,T$. The unnormalized matrix of spatial Choi amplitudes of the whole block is
$$
 C_2=\widehat L\, C_0\,\widehat R,\quad
 C_0=B\otimes T,\quad C_1=\widehat L\, C_0.
$$
Fixed leg reorderings are implicit. Explicitly, writing the central outer indices as $b_l,t_l,b_r,t_r$, and the two exterior legs of each bridge jointly as $x,y$,
$$
 C_2[(x,b_l,t_l),(y,b_r,t_r)]
 =\sum_{i,j,m,n} L[x,(i,j)] B[(b_l,i),(b_r,m)]\,
 T[(j,t_l),(n,t_r)] R[(m,n),y].
$$
Thus $\widehat L$ acts on $(i,j)$ and $\widehat R$ on $(m,n)$ with identities on the remaining legs. Both have expected left and right Gram matrices equal to identity by the Haar first moment.

Use $\operatorname{tr}_*=q^{-4}\operatorname{Tr}$, and set
$$
 m_{ij}=\mathbb E \operatorname{tr}_*(C_i C_i^\dagger)^j,\qquad
 D_i=\mathbb E\operatorname{tr}_* f(C_i C_i^\dagger),\qquad f(x)=x\log x,\quad f(0)=0 .
$$
All three mean spectral measures have first moment one. The final Gram matrix has trace $q^4$ by unitarity, so $4r_q\le4\log q-D_2$. Also $D_0=2G$, where $G$ is the exact expected one-crossing deficit $\mathbb E q^{-2}\operatorname{Tr}f(B^\dagger B)$.

## 2. A strict improvement for all local dimensions

For $i=1,2$ put $d_j=m_{ij}-m_{i-1,j}$. Then
$$
 D_i-D_{i-1}\ \ge\ \frac{d_2^2}{2d_3}>0 .                 \tag{2}
$$

Indeed, for the first step use the right Grams of $C_1,C_0$ as $X,Y$, respectively, and for the second use the left Grams of $C_2,C_1$. Then $\mathbb E[X\mid C_{i-1}]=Y$. Couple eigenvalues $x,y$ of $X,Y$ by the squared overlaps of eigenvectors divided by $q^4$, averaged also over the matrices. This is a scalar martingale coupling, $\mathbb E[x\mid y]=y$. The two marginals have the indicated spectral laws. Strict variance gain follows because all gates have full reshuffle rank almost surely (the swap witnesses a nonzero analytic determinant), and a bridge Gram is nonconstant (compare swap with identity). Thus $d_2=\mathbb E(x-y)^2>0$. Since
$$
 d_3=\mathbb E (x-y)^2(x+2y),
$$
the inequality $f(x)-f(y)-f'(y)(x-y)\ge(x-y)^2/[2(x+y)]$ and Cauchy–Schwarz give (2). The linear term cancels conditionally. At $y=0$ the coupling forces $x=0$, and integrability at small positive $y$ follows by conditioning and boundedness of $y|\log y|$ for bounded $y$.

Consequently
$$
 r_q\le\log q-\frac{G}{2}
  -\sum_{i=1}^2\frac{(m_{i2}-m_{i-1,2})^2}{8(m_{i3}-m_{i-1,3})}.      \tag{3}
$$

For a completely evaluable version, use the two-node lower bound for $G$ from #4805. With $u,v$ the second and third one-crossing moments, take the two nodes $\alpha,\beta$ given by the roots of $z^2-hz+h-u$ with $h=(v-u)/(u-1)$. The order $\alpha<1<\beta$ and positivity follow from $v>u^2$, $u>1$. Weights of mean one at these nodes give moments $u,v$. Their expectation of $f$ is a lower bound for $G$ by cubic Hermite interpolation and $f^{(4)}>0$.

Here are the finite calculations. For $j=2,3$ let $A_{\sigma\tau}=q^{-|\sigma^{-1}\tau|}$ on $S_j$, where $|\pi|$ is the minimum transposition length. Use the columns $a,b$ for the identity and full cycle, $v_*=a\circ b$, and $W=(A\circ A)^{-1}$. The circle denotes entrywise product. Set
$$
 F(z)=A\,\operatorname{diag}(z)W\operatorname{diag}(z)A,\qquad
 M(J,K)=q^{4(j-1)}v_*^T W(J\circ K)W v_* .
$$
The three moments in order are $M(bb^T,aa^T)$, $M(F(b),aa^T)$, $M(F(b),F(a))$. The one-crossing moment is $q^{2(j-1)}v_*^T Wv_*$. These identities follow by contracting the input/output permutations in §3, inserting or omitting each bridge. The two central gates each have one end attached directly to both external permutations, giving $v_*$. An inserted bridge has one external leg on each end, yielding $F$. Absent bridges attach the two legs directly to the same external permutation.

Run `python -I -B check.py` with SymPy for the [rational moments and numerical rates](output.txt). At $q=2$ the correction to $2G$ from (2) is at least $10380288/176203375$. For a direct numerical enclosure in (3) use $u=8/5,v=31/10$ and $\alpha,\beta=(25\mp\sqrt{265})/20$ after computing $h$ and the discriminant as above. The logarithms can be evaluated by the series for $2\operatorname{arctanh}((x-1)/(x+1))$ with a geometric tail.

## 3. Large-$q$ moments

Fix $j$. Use [unitary Weingarten integration](https://arxiv.org/pdf/math-ph/0402073) with input and output permutations on each gate. For the normalized $j$th moment each wire joining permutations $u,v$ contributes $q^{-|u^{-1}v|}$. External left legs carry a fixed full cycle $\gamma$, and right legs the identity. A gate with its two permutations $u,v$ contributes $W_{uv}=O(q^{-2|u^{-1}v|})$, with diagonal tending to one. The latter assertions also follow by a Neumann expansion of $A\circ A$ and the triangle inequality. There are twelve wires including the eight external legs, four gates and normalization $q^{-4}$, giving the remaining factor $q^{4(j-1)}$. This derives the finite rules above and applies for every fixed order once $q^2\ge j$.

Before accounting for any gate penalties, the wire cost alone is at least $4(j-1)$. At the input of $B$ there is a direct two-wire path from identity to $\gamma$, and another at the output of $T$. Each of the two remaining paths starts at an external right leg, traverses the incident right bridge end, then the central gate end at the same height, then the corresponding left bridge end and exits to an external left leg. These four paths partition the wires. Equality therefore requires equal input/output permutations at each gate and shortest paths for all four rows. In absolute permutation order this is exactly
$$
 \mathrm{id}\le R\le B,T\le L\le\gamma .                               \tag{4}
$$
Each such diamond contributes one. This includes the possibility $B=T$.

The geodesic interval is the lattice $NC(j)$ of noncrossing partitions, as in [Collins and Nechita](https://arxiv.org/pdf/0905.2313). Put $F_0(z)=\sum_{j\ge0}\mathrm{Cat}_j^2 z^j$. These are the moments of the product law in (1) (the one-factor moments follow by a beta integral). For fixed $L$ the count of lower triples factors over its blocks. In a block of size $h$ the count is $\sum_R |[R,1_h]|^2$. By the order-reversing Kreweras complement this is
$\sum_{\pi\in NC(h)}\prod_{D\in\pi}\mathrm{Cat}_{|D|}^2$.
The outer sum over $L$ applies the same noncrossing transform once more. A transform taking weights $F$ with constant one to moments $G$ satisfies $G(z)=F(zG(z))$, by separating the block containing one. Thus the diamond moment series is
$$
 M(z)=F_0(zM(z)^2).
$$
Moments start $1,1,6,54,586$. They are bounded by $|NC(j)|^4\le256^j$, so the limiting probability measure $\mu$ is unique and compactly supported. The mean spectral measures converge by moments, and uniformly bounded second moments justify convergence of the integral of $f$.

## 4. The deficit integral

On the negative real axis the series equation continues to the identity of transforms $M(-z)=F_0(-zM(-z)^2)$ for $z>0$, where each transform is $\int(1+zx)^{-1}d\mu(x)$ or its product-law counterpart. Both sides are real analytic and agree near zero. Thus $\mu$ has no atom at zero, since a positive limiting $M(-z)$ would force a zero limit on the right.

For either law $\nu$ write $u_\nu(t)=\int x/(x+t)\,d\nu$ and let $t_\nu$ denote its decreasing inverse. The transform identity gives $t_\mu(u)=(1-u)^2 t_0(u)$. For any compactly supported probability measure of mean one,
$$
 \int f\,d\nu=\int_0^\infty [(1+t)^{-1}-u_\nu(t)]\,dt .
$$
This follows by integrating to a finite cutoff first. The integrand is nonnegative by concavity. The product law has deficit one since each factor has mean one and deficit $1/2$ by beta differentiation. Since $t_\mu\le t_0$, layer-cake integration of the difference now gives (1)'s integral expression for $\lim_q D_2/4$. Finally Cauchy–Schwarz gives $u_0(t)>1/(4+t)$ using the product law's second moment four and its nondegeneracy. Hence the excess above one in $D_2$ in the limit is strictly greater than
$$
 \int_0^{1/4}(2-u)(1-4u)\,du=\frac{23}{96}.
$$
This proves (1). No interchange with the large-time limit is assumed.

The underlying model is discussed in [Nahum, Vijay and Haah](https://arxiv.org/abs/1705.08975) and [Zhou and Nahum](https://arxiv.org/abs/1804.09737). All results here concern entropy evaluated before averaging, and do not establish equality between operator and product-input rates.
