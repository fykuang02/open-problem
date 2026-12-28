# The condensate quench at triple coincidence with the time mean taken first

Partial result for [PC-90794, proposal #5817](https://github.com/OpenRSI-Foundation/physics-commons/issues/5817), related to Milestone 2(c). Write $c=\gamma>0$, $\tau=1/c$ and $N=L$ as in the question. For $N\ge3$ use the normal-ordered three-body contact
$$
 g_{3,N}(t)=\frac{N(N-1)(N-2)}{L}
 \int_{\mathbb T_L^{N-2}}|\psi_t(x,x,x,x_4,\ldots,x_N)|^2\,dx\,dx_4\cdots dx_N.
$$
The restriction will be of a continuous representative, justified below. Write $D_{3,N}$ for the diagonal ensemble in the periodic Bethe basis, and $\overline{u}$ for the time mean $\lim_{T\to\infty}T^{-1}\int_0^T u(t)\,dt$ at fixed size.

**Results.** At every $c>0$, $D_{3,N}$ has a thermodynamic limit $D_3(c)$ specified below. For some countable set $S\subset(0,\infty)$, whenever $c\notin S$,
$$
 \overline{g_{3,N}}=D_{3,N},\qquad
 \overline{|g_{3,N}-D_{3,N}|^2}\le e^{-b_cN}\quad(N\text{ sufficiently large}),
 \qquad b_c>0.
 \tag{1}
$$
The limiting diagonal function is analytic in $\tau$ at zero from the positive side and
$$
 \boxed{\displaystyle D_3(c)=\frac{32}{15c^2}-\frac{512}{45c^3}+O(c^{-4}).}
 \tag{2}
$$
In particular the result for actual time means holds with time **before** size and with $c\to\infty$ off $S$. At exceptional couplings the diagonal formula alone does not identify the mean. Neither the original time order nor the question's pair-contact limit is solved.

The leading constant was predicted by [Kormos et al.](https://arxiv.org/abs/1305.7202) and [De Nardis et al.](https://arxiv.org/abs/1308.4310). [Damböck, #6866](https://github.com/OpenRSI-Foundation/physics-commons/issues/6866) proves the reversed-order result for **pairs**, using Hellmann–Feynman for the diagonal and degeneracies and a one-coordinate trace estimate for fluctuations. Here triple coincidence is of codimension two and neither of those steps carries over directly. We use a bounded continuous rapidity functional for triples, a heat-kernel bound with dyadic energy bins, and a contour expansion with at least two non-pole variables.

## 1. Inputs and conventions

Use scaled rapidities $x_j=p_j/c$ and the probability measure $\nu_N=N^{-1}\sum_j\delta_{x_j}$. The label $I$ denotes an ordered set of Bethe quantum numbers, $E_I=\sum p_j^2$ and $p_I^{\rm ov}$ the squared overlap with the initial constant wave. Below we abbreviate $p_I^{\rm ov}$ to $w_I$. We use the following existing results with the conventions given below.

1. The periodic repulsive Bethe basis and the even and odd condensate overlaps, in the conventions of [#6866, proof `1–2](https://github.com/JD-AI-Research-Labs/physics-commons-pc90794/blob/30cfdadab065dbf444b14dfaee81ac12bab77865/proof.md), including [Dorlas](https://doi.org/10.1007/BF02097001), [Brockmann](https://arxiv.org/abs/1402.1471) and [Brockmann et al.](https://arxiv.org/abs/1403.7469). Only reflection-symmetric sets have weight. In particular $\sum w_I E_I=c(N-1)$ by the initial form energy.
2. [#6866, same proof, (7)–(11) and §4](https://github.com/JD-AI-Research-Labs/physics-commons-pc90794/blob/30cfdadab065dbf444b14dfaee81ac12bab77865/proof.md): under $w_I$, $\nu_N$ concentrates in the weak topology at
$$
 \nu_\tau(dx)= f(x)r(x)\,dx/(2\pi\tau),\qquad K(x)=2/(1+x^2),\qquad
 r=1+K*(fr)/(2\pi),
 \tag{3}
$$
with $f$ as in the question. Here $\nu_N$ and $\nu_\tau$ are the measures of that proof divided by $\tau$. Outside each weak neighborhood the probability is exponentially small in $N$ for fixed $c$.
3. [#6866, gap rigidity and (F6)](https://github.com/JD-AI-Research-Labs/physics-commons-pc90794/blob/30cfdadab065dbf444b14dfaee81ac12bab77865/fluctuations.md): on the symmetric labels and off a countable set, energies are distinct and a nonzero signed energy gap together with $Q_I=\sum_i(2I_i)^2$ of its first endpoint fixes the ordered pair. Also $Q_I\le C_c N^2E_I$ and $\max_I w_I\le C_c e^{-a_c N}$ with $a_c>0$. No quantitative lower bound on nonzero gaps is assumed.
4. For a diagonal contact we invoke [Pozsgay, (5.6)–(5.7)](https://arxiv.org/pdf/1108.6224#page=10), the finite-volume determinant identity with $(3!)^2$ multiplying the sum over unordered triples. [Hutsalyuk and Pozsgay, (106)–(110)](https://arxiv.org/pdf/2012.15640#page=12) give the same finite-size identity by the $q$-boson route. We use the normal-ordered convention throughout. In first quantization there are $N(N-1)(N-2)$ ordered choices. In particular the binomial coefficient printed in the coordinate display (2.7) would need a factor $3!$ for this convention. One can check the normalization of (5.6) independently at $N=3$: in (2.3) the sum of the scattering products at coincidence is $3!$ by alternation of their numerators over the Vandermonde. The squared normalized value there, multiplied by $3!$, gives $36\prod_{i<j}(p_i-p_j)^2/((p_i-p_j)^2+c^2)$ divided by the Gaudin determinant, as in (5.6). We use the determinant identity itself as an external input.

At fixed $N,c$ the evolving wave has a uniformly absolutely convergent coordinate expansion. Indeed by the Bethe equations in input 1, $|x_i|\ge 2\pi|I_i|/[cL(1+2\tau)]$ on symmetric sets. By the overlap formula (3) and determinant bound (4) there,
$$
 \sqrt{w_I}\le C_{N,c}\prod_{I_i>0}(1+I_i)^{-2}.
$$
These bounds are summable at fixed size. Each normalized wave is bounded in supremum norm by $\sqrt{N!}\,L^{-N/2}$, since the absolute scattering factors in the chamber formula cancel against the square root of the norm and the Gaudin matrix dominates $L\,I_{\rm id}$ ([Pozsgay, (2.3)–(2.6)](https://arxiv.org/pdf/1108.6224#page=2)). Chamber boundary values extend continuously by Bose symmetry and the contact matching conditions. This proves the claimed regularity without treating a general $H^1$ wave as having a triple trace. Time means and mean squares exist by uniform approximation by finite sums. For $c\notin S$ absence of degeneracies in the contributing set gives the first identity of (1).

## 2. The diagonal as a bounded continuous functional

For any probability law $\nu$ define
$$
 \mathcal L_\nu v(x)=\int K(x-y)(v(x)-v(y))\,d\nu(y),\qquad
 P_\nu=(I+\tau\mathcal L_\nu)^{-1}.
$$
The inverse on bounded functions is a probability transition. Put
$$
 B_\nu(x,dy)=\tfrac12 K(x-y)\nu(dy)+
 \left(1-\tfrac12 K*\nu(x)\right)\delta_x(dy).
$$
Then $P_\nu$ is $B_\nu$ iterated a geometric number of steps, with probabilities $(1-\theta)\theta^j$, $j\ge0$, $\theta=2\tau/(1+2\tau)$. Each step has conditional second moment of displacement at most one. The total displacement of $j$ steps has second moment at most $j^2$. Thus $P_\nu x$ and $P_\nu x^2$ are defined even without tail assumptions by integration at each starting point.

Let
$$
 W(x_1,x_2,x_3)=\prod_{i<j}\frac{x_j-x_i}{1+(x_j-x_i)^2},\qquad
 \mathcal D_\tau(\nu)=6\int W(x)\det[(P_\nu X^k)(x_i)]_{i=1,2,3;\ k=0,1,2}\,d\nu^{\otimes3}(x),
 \tag{4}
$$
where $X$ is the identity function. For $\nu_N$ this equals the finite Bethe diagonal. Indeed the physical Gaudin matrix is $L(I+\tau\mathcal L_{\nu_N})$ on the roots. In the quotient of determinants in input 4, left multiplication by its inverse leaves the identity outside three columns. The remaining minor contributes $L^{-3}c^3$ times the determinant in (4), the rational product contributes $c^{-3}$ times $W$, and the sum over triples becomes the empirical integral divided by $3!$ with the factor $N^3=L^3$. Repetitions vanish.

To prove boundedness and weak continuity, start three independent chains at $x_i$ and let their endpoints be $y_i$. The determinant is the expected Vandermonde $\prod_{i<j}(y_j-y_i)$ by row independence. Expand each endpoint difference as its initial difference plus the sum of the steps on the two chains with the appropriate signs. Each initial difference is bounded after multiplication by its own rational factor, and the bare rational factors are bounded. At most two step factors can occur on any one chain in a term. At fixed step counts the expected absolute value is therefore polynomially bounded in the total count, uniformly in all starts and all $\nu$. This is summable against the geometric probabilities.

For continuity at fixed step counts, realize each transition by drawing from $\nu$ and either accepting the proposal with probability $K/2$ or staying. Sum over all accept and reject choices. In each term any used displacement, to power at most two, is bounded when multiplied by the acceptance probability of that step. A rejected step has zero displacement. The resulting integrals over initial values and proposals are of bounded continuous functions against finite products of $\nu$. This proves weak continuity, including for atomic laws. Consequently
$$
 D_3(c)=\mathcal D_\tau(\nu_\tau)
$$
by input 2, with no loss from rare high rapidities. In particular each finite diagonal is bounded by $C_c$ uniformly in the energy and in $N$. Positivity of the triple trace form gives the same bound on individual off-diagonal elements by Cauchy–Schwarz.

## 3. Time fluctuations for triples

Write $C$ for the positive triple form and $P_M$ for the energy projector on $[0,M]$, with $M\ge1$. We first prove
$$
 \|P_M C P_M\|\le C_0 N^2 M .
 \tag{5}
$$
For $\eta=P_M\eta$ take $s=1/M$ and $\xi=e^{s H_{N,c}}\eta$, so $\|\xi\|\le e\|\eta\|$. The free heat semigroup dominates the repulsive one in absolute value. For completeness, if $H_0$ is free, the resolvents satisfy
$$
 |(1+tH_{N,c})^{-1}u|\le(1+tH_0)^{-1}|u|
$$
for real $u$, by first testing the form equation for nonnegative input against the negative part. With the resulting nonnegative solution, the free equation has the additional nonpositive source from the contact term. Testing the difference against its positive part proves the comparison. The trace commutes with these Lipschitz truncations. Positivity and comparison for all real parts of constant phase rotations extend the bound to complex data. Iterating and taking the strong limit yields $|\eta|\le e^{-sH_0}|\xi|$. This holds on the trace because both sides are continuous, the left being a finite Bethe sum by compactness of the finite-volume form embedding.

In coordinates 1 and 2 the free heat kernel at time $s$ has squared one-coordinate $L^2$ norm
$$
 L^{-1}\sum_{j\in\mathbb Z}e^{-2s(2\pi j/L)^2}\le C_1/\sqrt{s}.
$$
Take the free evolution in the remaining coordinates first. Apply Cauchy–Schwarz in coordinates 1 and 2 with their heat kernels centered at the third coordinate, and integrate over the other $N-2$ variables. This bounds the squared trace norm by $C_1^2\|\xi\|^2/s$. Multiplying by the prefactor in $C$ proves (5). This bound on a spectral compression does not require a global form estimate by $1+H_{N,c}$, which would be problematic at codimension two.

Work off $S$. In any finite sum of off-diagonal terms, group the phases by signed gap. The mean square is at most the maximum group multiplicity times
$$
 \sum_{(I,J)\text{ included}} w_I w_J |C_{IJ}|^2
$$
by Cauchy–Schwarz and exact time orthogonality. With both energies below $M$, the multiplicity is at most $C_c N^2 M$ by input 3. Use $\max_I w_I$, the squared column norm in (5) and $\sum_J w_J=1$ to bound this part of the mean square by
$$
 C_c N^6 M^3 e^{-a_c N}.
$$
To handle the rest, bin $1+E_I$ in $[2^j,2^{j+1})$ and $1+E_J$ in $[2^k,2^{k+1})$. Each bin has mass at most $C_c N\,2^{-j}$ or $C_c N\,2^{-k}$ by the initial form energy. The gap multiplicity inside this pair of bins is at most $C_c N^2 2^{\min(j,k)}$ by also using the reversed signed gap. Use the individual matrix-element bound of Section 2. This gives a mean square at most
$$
 C_c N^4 2^{-\max(j,k)}
$$
for each pair of bins or any subset thereof. Summing the **square roots** over the parts with at least one energy $\ge M$ gives at most $C_c N^2(1+\log M)M^{-1/2}$ in root mean square. Uniform convergence in time at fixed size justifies passing from finite sums to the whole contact. Taking $M=\exp(a_cN/6)$ and applying the triangle inequality proves (1) after absorbing polynomial factors. This argument gives no size-independent waiting time.

## 4. A regular contour expansion

Keep $c>0$ large for now. Define
$$
 h_j(z)=z^j+\int K(z-y) h_j(y)f(y)\frac{dy}{2\pi}, \qquad 0\le j\le2,\qquad
 d\lambda_\tau(y)=f(y)\frac{dy}{2\pi\tau}.
$$
In particular $h_0=r$. On the real line $h_j=r P_{\nu_\tau} X^j$ by (3) and the resolvent equation. The equation for $P_{\nu_\tau}$ extends to quadratics by the geometric-series moment bound. The integral corrections $h_j-z^j$ are bounded because $\nu_\tau$ has a second moment and $P_{\nu_\tau} X^j$ has at most quadratic growth. Thus (4) becomes
$$
 D_3(c)=6\int W(z)\det[h_k(z_i)]_{i=1,2,3;\ k=0,1,2}\,\prod_{i=1}^3 d\lambda_\tau(z_i).
 \tag{6}
$$

We extend the contour argument of [#6866, strong coupling](https://github.com/JD-AI-Research-Labs/physics-commons-pc90794/blob/30cfdadab065dbf444b14dfaee81ac12bab77865/strong.md). Put $\sigma=1/8$,
$$
 F(w)=\sum_{n\ge0}\frac{(4\tau)^n}{n!(w)_n},\qquad
 B_\tau(z)=F(2-2iz)F(2+2iz),\qquad d(z)=z^2(z^2+1/4),
 \quad f(z)=\frac{\tau^2B_\tau(z)}{d(z)+\tau^2 B_\tau(z)}.
$$
Here $(w)_n$ denotes the rising factorial and the expression for $f$ follows from the Bessel series, as in input 2. On $|\operatorname{Im} z|\le\sigma$ one has $B_\tau(z)=1+4\tau/(1+z^2)+O(\tau^2)$ uniformly. The denominator has two zeros in this strip for small nonzero $\tau$, by comparing with $d$ away from the origin and using Rouché on a small fixed circle. After scaling $z=\tau v$ the roots extend analytically by the implicit function theorem at $v=\pm2i$. For real small positive $\tau$ the upper pole is
$$
 p=2i\tau+O(\tau^2).
$$
Shifting each $\lambda_\tau$ integral to $\mathbb R+i\sigma$ adds an evaluation at $p$ with weight
$$
 b_\tau=i\,\operatorname{Res}_{p} f/\tau=1+O(\tau).
$$
This weight extends holomorphically by the derivative formula. No difference pole is crossed.

More explicitly, the shifted $h$-integral operator on bounded holomorphic functions continuous up to the strip boundary is
$$
 T_\tau v(z)=\tau b_\tau K(z-p)v(p)+
 \tau\int_{\mathbb R+i\sigma} K(z-y)v(y)\,d\lambda_\tau(y).
$$
It has norm $O(|\tau|)$ and is holomorphic for small complex $\tau$ after continuation from positive $\tau$. Evaluation at the moving pole is holomorphic in operator norm by the Cauchy estimates, and the line density is $O(|\tau|/(1+|y|^4))$. The same applies to the three vectors $T_\tau X^j$ in this space. Hence
$$
 h_j=X^j+(I-T_\tau)^{-1}T_\tau X^j,\quad
 h_0(z)=1+\tau K(z)+O(\tau^2),\quad h_j(z)=z^j+O(\tau^2)\ (j=1,2).
$$
For positive $\tau$ this solves the unshifted equations by moving the line back. Uniqueness of bounded corrections there follows by contraction for small $\tau$ since $\int f/(2\pi)\le\tau$. The integrands in (6) grow at most quadratically in each variable apart from the line densities. This justifies the shifts and holomorphic expansion by dominated convergence, including terms with evaluation at $p$. Terms with at least two pole evaluations vanish identically by coincident rows. In particular (6) starts at order $\tau^2$.

## 5. The two coefficients

For $z=iu$ let $\int_u$ denote upward integration over $\operatorname{Re}u=1/8$ with measure $du/(2\pi i)$. Set
$$
 M(u)=\frac1{u^2(u^2-1/4)},\qquad
 P(u)=\frac{u^2}{u^2-1},\qquad
 J(u)=\frac{P'(u)}{P(u)}=\frac{-2}{u(u^2-1)} .
$$
The letter $P$ without subscript is a scalar rational function here. On each line the shifted measure contributes
$$
 \tau M(u)\left(1+\frac{4\tau}{1-u^2}+O(\tau^2)\right).
$$
Also $\int_u M(u)=-4$ by closing left. Since $\int h_0\,d\lambda_\tau=1$ from (3) and $h_0(p)=1+2\tau+O(\tau^2)$, this gives $b_\tau=1+2\tau+O(\tau^2)$.

At zeroth order the product $W\det[h_k]$ is the product of the three factors $P(u_i-u_j)$. With one evaluation at $p$, the determinant has a further **relative** first-order correction $2\tau$ at fixed nodes to the accuracy needed: only its first column has a linear correction, and at pole position zero only the pole row contributes to that correction by expansion in this column. Thus this statement can be used as an additive identity also when two line variables coincide. Shifting the pole position in $u$ from zero to $2\tau+O(\tau^2)$ contributes $-2\tau(J(u)+J(v))$ for the two line variables $u,v$.

Writing $U=M(u)M(v)P(u)P(v)P(u-v)$, define
$$
 A=\int_u\int_v U,\qquad
 H=\int_u\int_v U\left(4+\frac{8}{1-u^2}-4J(u)\right),\qquad
 B=\int_u\int_v\int_w M(u)M(v)M(w)P(u-v)P(v-w)P(w-u).
$$
In $H$ the two line corrections and the two moving-pole terms have been paired by symmetry. The constant $4$ includes both the residue weight and the determinant correction. There are three choices for a single pole. The zero-pole contribution starts with $B$. Consequently
$$
 D_3(c)=18A\tau^2+(18H+6B)\tau^3+O(\tau^4).
$$
Closing successively to the left gives
$$
 A=16/135,\qquad H=-416/675,\qquad B=-32/675.
$$
For reproducibility, the [exact residue calculation](check.py) integrates $u$, then $v$, then $w$ where present. It checks decay at infinity, factors the denominator, uses the derivative of order one less than each pole multiplicity and cancels the combined rational function before each subsequent integration. Every pole is affine with rational coefficients in the remaining variables. Its real part is obtained by replacing those variables by $1/8$, and the program checks strict separation from the contour. Coincidences among poles on the same side are handled by continuation of their sum. This proves (2).

## Reproduction

Run `python -B -I -X utf8 check.py` in this directory with SymPy 1.14.0. The script also compares the finite determinant and the transition formula by rational matrix algebra on selected root lists. Those lists check an algebraic identity without imposing the Bethe equations. [Output](check_output.txt) · [Work log](log.md).
