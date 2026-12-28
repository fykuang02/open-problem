# Local annihilators, hole motion and currents in the spin-one cage tower

[Physics Commons PC-5632](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5632) · Partial result giving a structural refinement

The separation $r\ge2$ and the density range $R\ge2$ are fixed, and the even ring is arbitrarily long. A *hole* denotes a site in the physical spin-zero state. Write $\delta K=K\otimes I-I\otimes K$. Work over the reals for Hermitian densities and quotient by identities and $\delta K$.

[Qian's #6922](https://github.com/OpenRSI-Foundation/physics-commons/issues/6922) gives a finite linear test at every range, proves that the energy is $aN+b+cn$, and computes total dimensions through range three. We use those results. The aim here is to extract the families inside this space, in particular which directions actually require cancellation between translates. We call a density **local annihilator** if each translate kills every tower state separately.

## Results

1. At **every** separation and range put
$$
 d_m=m+1+m\min(m,2r)+(m-1)\mathbf1_{m>r},\qquad
 F_R=(3^R-d_R)^2-(3^{R-1}-d_{R-1})^2 .
$$
The subspace represented by local annihilators has dimension $F_R$. Section 1 gives all these matrices directly.

2. For **$r\ge2R$** the full parent quotient has dimension
$$
 \boxed{\displaystyle F_R+2+(R-1)+\left\lceil\frac{(R-1)^2}{2}\right\rceil-1.}
$$
Beyond the local annihilators and two one-site fields, the directions are exactly one hop for each distance $1,\ldots,R-1$ and a space of currents described by two parity blocks of a Hermitian matrix. The construction below gives representatives without solving ring equations. For instance at $R=4$ the dimension is $3413$, with $3404$ local annihilators, two fields, three hops and four currents.

3. At **range three**, for $r\ge3$ the $197$ directions consist of $192$ local annihilators, two fields, two hops and one spin current. For $r=2$ the split of $163$ is $140$ local annihilators, two fields and $21$ directions requiring cancellation. [Explicit additional generators](check_output.txt) include processes changing the hole count by two. Section 5 specifies their notation and verification.

No internal symmetry is assumed. For arbitrary $R>3$ with $2\le r<2R$, the local count applies but we do not assert the separated formula for the entire quotient.

## 1. The local support and its gauge

Use $a(z)=|-\rangle+z|+\rangle$. In absolute site coordinates form $w_i(z)$ with holes at $i,i+r$, letters $a((-1)^jz)$ in the intervening open arc and $a(-(-1)^jz)$ elsewhere. The generating polynomial of the specified tower is $W(z)=\sum_i(-1)^i w_i(z)$. This follows by counting the occupied letters after the start, omitting the second hole. On deleting holes the signs of successive occupied letters alternate.

The local support $D_m$ is the span of the vectors obtained by contracting $W(z)$ outside an $m$-site interval with arbitrary bras for all $z$. Equivalently take the span of coefficients in the following polynomial vectors.

* With no holes, use $A_m(z)=a(z)\otimes a(-z)\otimes\cdots$.
* With one hole in position $j$ (starting at zero), insert it in $A_{m-1}(z)$ whenever $j<r$ or $j\ge m-r$. Denote this vector by $A_m^j(z)$.
* When $m>r$, include a single **sum** of two-hole words. Sum over starts $i=0,\ldots,m-r-1$ with factor $(-1)^i$, using exactly the internal letters of $w_i(z)$ with coordinates relative to the interval.

Indeed fixing both holes outside selects a unique start. Fixing one outside permits just one partner inside when the interval is contiguous and the ring sufficiently long. The admissible partners are precisely those listed. With neither outside, all starts inside have identical exterior letters. Choosing the exterior occupied spins all minus attains each polynomial, up to a sign or $z\mapsto-z$. Taking other exterior components only multiplies by scalars at each fixed $z$. These alternatives have disjoint hole patterns, and different powers of $z$ have different plus counts. Every listed coefficient through the occupied length is nonzero, giving $\dim D_m=d_m$.

Thus the arbitrary Hermitian matrix supported on $D_R^\perp$ gives exactly the local annihilators before quotienting. To count telescopes in this class suppose $\delta K$ kills $D_R$. On a zero-free alternating product, consecutive placements of $K$ agree. Moving to a disjoint placement shows that the original product is an eigenvector on its window. The eigenvalue is constant in $z$ by continuity and the finite spectrum. Subtract this scalar from $K$.

Now $K_x W(z)$ is independent of position and $K$ kills the no-hole alternating inputs. Only terms with a hole in window $x$ can contribute. Choose a window $y$ far enough that the other hole is also outside $y$ on all such terms. In $y$, the vector $K_x W(z)$ lies in the no-hole alternating support. But $K_y W(z)$ is orthogonal to that support by Hermiticity. Therefore both vanish, so $K$ kills $D_{R-1}$. Conversely any such $K$ works. The kernel of $\delta$ consists only of scalars by comparing disjoint placements. Subtracting the dimensions gives $F_R$. The usual telescopes exhaust zero sums by trimming exterior identity factors in a product operator basis, as in [#6922, §4](https://github.com/QingyunQian/OpenProblemHunter/blob/dba8d0fd5affc5b1024d52418549f91a2deaea84/problems/PC-005632-solution/proof.md).

## 2. Isolating the holes for $r\ge2R$

By the affine-energy theorem in [#6922, §1](https://github.com/QingyunQian/OpenProblemHunter/blob/dba8d0fd5affc5b1024d52418549f91a2deaea84/problems/PC-005632-solution/proof.md), subtract a scalar, a multiple of the hole projector and a multiple of the plus projector. These two fields give independent directions since their ring sums take values $2$ and $n$. The remaining Hermitian density $g$ satisfies $H(g)W(z)=0$ with $H(g)=\sum_x g_x$.

**Removing the bulk.** We show that for some possibly non-Hermitian $K$,
$$
 (g-\delta K)A_R(z)=0 .
\tag{1}
$$
Here and below equalities in $z$ are polynomial identities. First fix $z$ and use a site-dependent basis consisting of the background letter, $|+\rangle$ and the hole. For a window deep on the long exterior arc, describe the output of $g$ by its deviations from the background. For each nonempty pattern trimmed to its first and last deviations, the sum of coefficients over all paddings to length $R$ is zero, at either parity of the first deviation. In fact project $H(g)W(z)$ onto the output with that distant pattern and the original holes. Only windows covering the pattern can contribute for the chosen start. To see that other starts cannot contribute, first fix the holes in a bounded neighborhood of the original pair. A different start producing them would have to change a hole there, so its own pair and its window stay in that neighborhood enlarged by $2r+2R$. The distant background is unchanged. This argument also allows the distant pattern to contain holes. For the empty pattern, the two parity coefficients sum to zero. Project onto the original word using the same letter basis along each arc. Only the original start can give that pair of holes because a single range-$R$ window cannot move the pair or move one hole by $2r$. Increasing the exterior length by two adds precisely these two empty coefficients.

These relations give the two parity versions of (1) at fixed $z$. For each nonempty trimmed pattern, coefficients on its consecutive paddings sum to zero and are therefore differences of adjacent paddings. The shorter padding supplies $K$ on the prefix and on the suffix of the next window, with parity fixed by the absolute first deviation. For the empty pattern the two opposite coefficients are one difference of parity scalars. This works even for a pattern of width $R$, whose coefficient must vanish.

For clarity, we justify that the resulting maps are linear on the local support. Let $k_\pm(z)$ be the two unknown output vectors of length $R-1$ for alternating inputs beginning with $a(\pm z)$. Their equations have the form
$$
 g A_R(\pm z)=k_\pm(z)\otimes a(\pm(-1)^{R-1}z)
              -a(\pm z)\otimes k_\mp(z).
$$
The preceding construction gives polynomial solutions since the change of basis using $|+\rangle$ has constant determinant. The kernel is a common scalar times $(A_{R-1}(z), A_{R-1}(-z))$ by propagating the equality to disjoint windows. At infinity use $u=1/z$ and rescale each background letter by $u$, replacing the second basis vector by $|-\rangle$. The same linear relations hold for $u\ne0$ by the existence of the preceding solutions, and at zero by polynomial continuation. This gives solutions polynomial in $u$ for the rescaled equations. Multiplying them by $z^{R-1}$ gives Laurent solutions with highest power at most $R-1$. Their difference from the first solutions is a Laurent multiple of the kernel vector, as seen from the all-minus entry. Subtract the nonnegative powers of this multiple from the first solutions times the kernel vector. The resulting solutions are polynomial with degree at most $R-1$ since the residual negative powers times the kernel have degree at most $R-2$. Average under parity exchange and $z\mapsto-z$. We have $k_-(z)=k_+(-z)$, so a single linear $K$ on the independent coefficients of $A_{R-1}$ realizes both. This proves (1).

**Response of one hole.** Set $g'=g-\delta K$. The global operator is unchanged. In $H(g')w_i(z)$ only windows meeting a hole contribute. Each hole has a response on a neighborhood of $2R-1$ sites formed by summing its $R$ windows. Outside that neighborhood the product is unchanged. Both kinds of endpoint present the same compressed alternating input up to $z\mapsto-z$. We claim that a response can only translate its hole through $d$ occupied spins, maintaining the compressed order, with a scalar coefficient independent of $z$.

Here are the output cases, for generic $z\ne0$ and a sufficiently long ring.

* Two or more holes produced in the acting window leave a cluster of width at most $R$ plus a unique untouched hole at distance at least $r-R+1>R$ from the cluster. Thus the untouched hole is identified, and the initial partner is uniquely determined by which side the cluster lies on. The projected response vanishes.
* If only the untouched hole remains, the two possible partners were at distances $\pm r$. Their response neighborhoods are disjoint. On the intervening arc between the untouched hole and one neighborhood there is a site with opposite background signs in the two contributions. Its two letters are linearly independent. Hence both contributions vanish separately.
* At original separation the two responses of the same input are on disjoint neighborhoods. Cancellation forces each to be proportional to the original product there. Such a scalar is constant. Indeed the all-minus occupied entry makes it polynomial in $z$ and the all-plus entry bounds the degree by zero. Both endpoint types therefore have the same scalar, which must vanish.
* At separation $r-d$ with $1\le d<R$, one can move the left hole right by $d$ or the right hole left by $d$ from the other start. The two original moving centers are separated by $r+d$, hence the response neighborhoods are disjoint. Outside them the two background words agree. On either neighborhood the other term is a fixed product with the hole in its shifted position. Equality of these two simple tensors forces each response to be proportional to the corresponding shifted product. This product is precisely obtained by sliding the occupied letters across the hole without permuting their order. The all-minus and all-plus argument again gives a constant. Rightward motion of a left hole and leftward motion of a right hole determine **both** directions for either endpoint, because all $z$ are available and changing endpoint type just changes its sign.

Thus this argument also determines the response at increased separation. Let $\alpha_d,\beta_d$ be rightward and leftward amplitudes. The start signs give $(-1)^d\alpha_d+\beta_d=0$. Hermiticity gives $\beta_d=\overline{\alpha_d}$ by taking the all-minus matrix element and its reverse. In the reverse input the two holes are still at distance at least $R$, so the same isolated-window rule applies.

For each $d$ let $T_d$ send $|0s_1\ldots s_d\rangle$ to $|s_1\ldots s_d0\rangle$ for $s_j=\pm$, vanishing on other inputs. The allowed hop terms are
$$
 \alpha_d T_d+\overline{\alpha_d}T_d^\dagger,\qquad
 \alpha_d\in\mathbb R\ (d\text{ odd}),\quad
 \alpha_d\in i\mathbb R\ (d\text{ even}).
$$
They annihilate the tower by the two-start cancellation in both directions. Their coefficients can be read off separately on fixed-start all-minus inputs. After subtracting them the response of **each** hole vanishes.

## 3. From zero response to a local telescope

The residual density after (1) and hop subtraction kills the no-hole input and has zero summed response at each isolated hole. It is $\delta K'$ on $D_R$ for a map vanishing on the shorter no-hole input. To verify this, view the $R$ window outputs on the $2R-1$ sites around the hole as vectors $v_1,\ldots,v_R$ from left to right. Each has fixed exterior letters and $\sum v_j=0$. For $1\le j<R$ the partial sum through $j$ has fixed letters to the right of window $j$ and, by the complementary sum, to the left of window $j+1$. Removing these letters gives a vector on the overlap of length $R-1$ containing the hole. Take its negative as the output of $K'$ there. Then the consecutive differences reproduce all $v_j$.

These overlap vectors are polynomial, by contraction of the exterior with all minus. Their degree is at most $R-2$. The full partial sum has degree at most $2R-2$ and factors out $R$ exterior letters whose all-plus coefficient is a nonzero multiple of $z^R$. For each hole position in the shorter window the compressed alternating parameter is $z$ or $-z$, and this construction only uses that parameter. Its coefficients therefore define a linear map on $A_{R-1}^j$ for each position, independently. This proves the telescope assertion.

Consequently the Hermitian density after subtracting the hops agrees on $D_R$ with $\delta L$ for some complex $L$. Write $L=B+iQ$ with $B,Q$ Hermitian. The term $\delta B$ is a gauge. If $P$ projects onto $D_R$, the remaining prescription $i\delta Q P$ admits a Hermitian extension precisely when
$$
 P\delta Q P=0 .
\tag{2}
$$
One representative is $i[\delta Q,P]$. Its ring sum kills the tower since it acts like a telescope on every local input. Two extensions differ by a local annihilator. Only the compression of $Q$ to $D_{R-1}$ matters for (2), and the part mapping out of $D_{R-1}$ can be absorbed by a Hermitian gauge whose action there matches that part multiplied by $i$. Explicitly, for $P'$ projecting onto $D_{R-1}$, take $i[(I-P')QP'-P'Q(I-P')]$ as this Hermitian shorter density.

There is no further identification except scalar compression. Indeed if a complex $\delta L$ vanishes on $D_R$, the disjoint placement argument of §1 makes $L$ scalar on the no-hole input. After removing that scalar, apply the equality to the one-hole input with hole first. The suffix is zero-free, so $L$ kills the shorter input with first hole. Moving the hole one site at a time proves the same for every position. Thus a gauge equating two current prescriptions forces their compressed $Q$ difference to be scalar by taking the anti-Hermitian part.

## 4. Solving the current equation

Write the matrix elements of $Q$ between the shorter polynomial vectors as polynomials in $w,z$, with $w$ the formal bra parameter and $z$ the ket parameter. Put $K_0(w,z)$ for the no-hole block. Equation (2) states that prefix and suffix insertions have equal matrix elements on $D_R$. A shared occupied exterior letter contributes $1+wz$.

For distinct hole positions, moving both one step to the left reduces the equality to that for the shifted positions with parameters $-w,-z$. When one hole reaches the first site the opposite exterior letters are orthogonal. Thus the block vanishes. The identical argument eliminates no-hole to one-hole blocks. On two zero-free vectors the equality gives $K_0(w,z)=K_0(-w,-z)$. With both holes first it gives $K_0=(1+wz)q$, where $q$ is the first shorter hole block. Translating the hole inwards forces all diagonal hole blocks to equal this same $q$, since $q$ is invariant under simultaneous sign reversal. The last-site relation is then automatic. Conversely these blocks satisfy every equality.

Hence take **any** Hermitian polynomial coefficient matrix of degrees $0,\dots,R-2$ in each argument supported on equal parity indices. Use its polynomial $q$ on every diagonal hole block, and $(1+wz)q$ on the zero-free block. The coefficient vectors form bases, so these matrix elements determine a Hermitian compression, extended by zero on its complement. This gives all representatives in §3. The two parity block sizes are $\lceil(R-1)/2\rceil$ and $\lfloor(R-1)/2\rfloor$. The sum of their squared sizes is $\lceil(R-1)^2/2\rceil$. Remove the one scalar choice $q=(1+wz)^{R-2}$. This proves the dimension and construction.

## 5. Range three including the short separations

The two hops $d=1,2$ still work for $r=2,3,\dots$. At $r=d$ the inward processes are both blocked. A third common representative is the sum of the spin exchanges
$$
 i\big(|+-\rangle\langle-+|+|+0-\rangle\langle-0+|-\mathrm{h.c.}\big).
$$
Here the shorter term is padded by identity. The current visits every consecutive pair in the compressed occupied string, since holes are isolated. It kills each fixed-start alternating product after summation because the two types of unlike neighbors occur equally often on a cycle and each swap changes the sign of the amplitude. These three directions are independent modulo the local class. All-minus separated pairs detect the hops. For the current take a no-hole one-plus plane wave. Its eigenvalue is proportional to $\sin k$, vanishing linearly at $\pi$. A local annihilator has expectation $O((k-\pi)^2)$ there, since on a window the one-plus amplitude vector is within $O(|k-\pi|/\sqrt N)$ of the alternating support and both bra and ket may be projected onto its complement. The zero-plus part gives zero. Summation over windows proves the bound, also along the allowed momenta $k=\pi+2\pi/N$.

For $r\ge3$ the dimension $197$ from [#6922, §§3–5](https://github.com/QingyunQian/OpenProblemHunter/blob/dba8d0fd5affc5b1024d52418549f91a2deaea84/problems/PC-005632-solution/proof.md) makes these exhaustive after $192$ local directions and two fields. For $r=2$ use the additional rows in [check_output.txt](check_output.txt). Each `a/b` means $|a\rangle\langle b|$ with physical symbols $-,+,0$. For the displayed real matrix $V$, `S` completes the other triangle symmetrically without doubling the diagonal, `A` means $i(V-V^T)$, and `C` gives **both** $V+V^T$ and $i(V-V^T)$. The ordered pair is the change in hole count and plus count of the displayed entries. The extra directions consist of four neutral ones, two changing plus count only, and twelve changing hole count by two. For example $|000\rangle\langle-0-|$ and its adjoint give two Hermitian directions. Creation on either side of the original pair produces the same four-hole string with opposite start signs. The reverse action requires three adjacent holes, absent in the input.

Run `python -B -I -X utf8 check.py`. The first test counts (2) by direct integer elimination through range eight. The range-three generator test uses the five even sizes $2(r+3)+2,\ldots,2(r+3)+10$ for $r=2,3$, with all output equations separated by changes in both counts. At each size it expands $W(1)$ using the two independent alternating letters and the hole. Fixing the change of plus count makes different input powers land in distinct output sectors, so testing at one suffices. Translation by two identifies equal equations. For a nonzero charge change the transpose equations are imposed separately. The program constructs the span of local annihilators and gauges, inserts the three common directions, then extends by exact rational null vectors. Its dimension check includes all 80 telescopes before quotienting. The five-size sufficiency follows from [#6922, §2](https://github.com/QingyunQian/OpenProblemHunter/blob/dba8d0fd5affc5b1024d52418549f91a2deaea84/problems/PC-005632-solution/proof.md), where the rescaled norm is a polynomial of degree at most four. The arbitrary-range separated theorem above does not rely on extrapolating these tests.

## Related work

[Mohapatra, Moudgalya and Balram](https://arxiv.org/abs/2511.14878) introduced the cage states and studied their protection by local operators. [O'Dea et al.](https://arxiv.org/abs/2601.14206) prove spacing constraints for Dicke and product-vacuum quasiparticle towers. Here the affine spectrum is taken from the cage-specific argument of #6922. [Wang, Gotta and Moudgalya](https://arxiv.org/abs/2611.00203) develop generalized parent constructions for injective and block-injective matrix product states using non-Hermitian telescopes. The argument here treats the delocalized pair and all coefficients of its generating product simultaneously. It separates genuine displacement of a hole from the resulting compressed current equations.
