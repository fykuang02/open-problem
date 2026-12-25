# A uniform directional comparison for the anisotropic cubic Ising model

This is a partial result for [Physics Commons PC-627](https://openrsi.foundation/openrsi-physics/commons/p/PC-000627/), block B6 of the [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/). We use the edge comparison in [Huai-Ming Yu, #4685, §§2–3](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627/proof.md). We give the details here. The main changes are a punctured-lattice estimate for pinned covariances, a joint constraint on the moments in its denominator and a second conditioning step that uses both collinear edges at a site.

## 1. Statement

Spins are $\pm1$, external field zero, with log weight $\sum_e K_e\sigma_{e^-}\sigma_{e^+}$ on undirected nearest-neighbour edges of the cubic torus of side at least 8. Each coupling may vary independently in

$$
 L=\tfrac12\log(3/2)\ \le K_e\le\ H=\tfrac12\log(8/5).
$$

Let $\phi$ be the $q=2$ random-cluster law with $p_e=1-e^{-2K_e}$. For any increasing, real, parameter-independent function $F$ of the open bonds write $D_e=\partial_{K_e}\phi(F)$ and $D_i=\sum_{e\parallel i}D_e$ when the subscript is an axis. The latter is the response to adding the same increment to all bonds along that axis. For distinct axes $i,j$,

$$
 \boxed{\quad D_j\ \ge\ \frac{111127}{20000000}\,D_i\ >\ \frac1{180}D_i
 \quad\text{if }D_i>0.\quad} \tag{1}
$$

When $D_i=0$ the weak inequality holds. In particular the factor $1/180$ is valid without a strict-positivity requirement. The earlier certified factor for the directional comparison on the homogeneous box was $736/711555$. No optimality is asserted. The new **single-edge** factor proved below is $4425/10^6$. The larger number in (1) is for sums over directions.

## 2. One edge and two edges

Expanding the Ising factors gives bond weights proportional to $2^{k(\omega)}\prod_{e\,:\,\omega_e=1}(e^{2K_e}-1)$, with $k$ the component count including isolated vertices. Given spins, equal-sign edges independently open with probability $p_e$ and other edges close. Given bonds, clusters have independent fair signs. Write $I_e$ for the open indicator. Then
$$
 D_e=\frac2{p_e}\operatorname{Cov}(F,I_e).
$$
The component count is supermodular by submodularity of graphic rank. The FKG inequality thus applies also under fixed bond assignments. Conditioning on $I_e$, using association on each slice and linearity of conditional means in a binary variable, gives
$$
 D_f\ge R_{ef}D_e,\qquad
 R_{ef}=\frac{p_e}{p_f}
 \frac{\operatorname{Cov}(I_e,I_f)}{\operatorname{Var}(I_e)}.          \tag{2}
$$
The covariance quotient is the difference in conditional means of $I_f$ between the open and closed slices of $I_e$. In either slice the weight of $e$ cancels. Thus $R_{ef}/p_e$ is independent of $K_e$, also with another edge previously fixed. The smallest $R_{ef}$ over $K_e$ occurs at $K_e=L$.

Use vertices $o=0,\ x=e_i,\ y=e_j,\ z=-e_i$ with $e_i,e_j$ coordinate vectors. Denote the three edges $ox,oy,oz$ by $e,f,h$. We will verify
$$
 R_{ef}\ge a=\frac{4425}{10^6},\qquad
 R_{ef\mid I_h=s}\ge b=\frac{1331}{10^6}\qquad(s=0,1).            \tag{3}
$$

To combine them, let $f$ be the response under test. Condition first on $I_e$. The covariance of conditional means contributes at least $aD_e$ to $D_f$. On each slice use (2) with $h$ playing the role of $e$ in the second bound of (3), reflecting the local coordinates. Its coefficient may be replaced by $b$ because the conditional covariance with $I_h$ is nonnegative. The expected within-slice contribution is at least $b(D_h-R_{eh}D_e)$, by total covariance again. Thus
$$
 D_f\ \ge\ (a-b R_{eh})D_e+bD_h.                               \tag{4}
$$
Conditional on all other bonds the opening probability of $h$ is either $p_h$ or $p_h/(2-p_h)$. Both partial conditional means lie in the same interval. Since $1/3\le p_e,p_h\le3/8$,
$$
 R_{eh}\le p_e(1-1/(2-p_h))\le3/20.
$$
Summing (4) over origins counts each undirected $i$-edge once under each of the roles $e,h$ and each $j$-edge once. This proves (1) from (3). The subtraction in (4) is essential.

## 3. Pinned spin covariance

At $K_e=L$ put $m=\langle\sigma_x\mid\sigma_o=+\rangle$ and $C=\operatorname{Cov}(\sigma_x,\sigma_y\mid\sigma_o=+)$. The same definitions apply after deleting $h$ or identifying its two endpoints for its closed or open slice respectively. These zero-field graphs retain spin-flip symmetry. For $u=\phi(I_e)=p_e(1+m)/2$, conditional independence given spins gives $\operatorname{Cov}(I_e,I_f)=p_ep_f C/4$. Consequently
$$
 R_{ef}=\frac{p_e^2 C}{4u(1-u)}
       =\frac{C}{(1+m)(5-m)} .                                 \tag{5}
$$

We use the standard ferromagnetic Griffiths inequalities (GKS) and the GHS inequality that truncated two-point functions decrease when nonnegative fields increase. A proof of the needed versions is included below following [Yu §3](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-627/proof.md). In (5), $m\in[0,1]$ and the denominator increases on that interval. With $o$ pinned, add a plus pin at $z$ in the closed slice. This decreases $C$ and increases $m$ weakly. In the open slice $z$ is already pinned. The two resulting graphs coincide because the bond between fixed pins has no effect.

For the unconditioned bound use $P=\{o\}$, and for the conditional bound use $P=\{o,z\}$. Delete $P$ and denote the remaining zero-field graph by $B$. The pin fields are on the exterior neighbours $W$ of $P$, numbering $n=6,10$ respectively. Each has one pin neighbour. Keep the field at $x$ equal to $L$ and raise all other pin fields to $H$ by GHS and GKS. Leave the internal couplings of $B$ unchanged. Denote the fields by $b_v$ and set
$$
 S=\sum_{v\in W}b_v\sigma_v,\quad
 A=E_B\cosh S,\quad X=E_B[\sigma_x\sinh S],\quad
 g=E_B\sigma_x\sigma_y .
$$
The field-free expectation is $E_B$. After this tilt the mean at $x$ is $X/A$. Write $C_b$ for its tilted covariance with $y$. A valid lower bound on (5) is therefore
$$
 \frac{A^2 C_b}{(A+X)(5A-X)} .                                 \tag{6}
$$

## 4. A numerator bound which also constrains the denominator

For any finite zero-field ferromagnet the coefficients of $A^2C_b$ in the nonnegative field variables are nonnegative. Indeed, with independent zero-field copies $\sigma,\tau$ this quantity is
$$
 \tfrac12 E[(\sigma_x-\tau_x)(\sigma_y-\tau_y)
       \exp\{\textstyle\sum_v b_v(\sigma_v+\tau_v)\}].
$$
Condition on the disagreement set. The first spins in that set and its complement form independent zero-field ferromagnets with doubled internal couplings. The prefactor vanishes unless $x,y$ both disagree, in which case it is $2\sigma_x\sigma_y$. The exponential involves only agreement spins. Every coefficient is nonnegative by GKS.

Keep the constant term and terms supported on just one field $w\ne x,y$. Tilting only at $w$ gives the exact expression $g\cosh^2 b_w-G_{xw}G_{yw}\sinh^2 b_w$, where $G_{uv}=E_B\sigma_u\sigma_v$. Thus
$$
 A^2 C_b\ge g+\tfrac9{160}\sum_{w\in W\setminus\{x,y\}}
                (g-G_{xw}G_{yw}) .                             \tag{7}
$$
Here $\sinh^2 H=9/160$. Each bracket is the covariance with $w$ fixed plus in $B$. Applying just the constant-term bound on $B\setminus\{w\}$ gives
$$
 g-G_{xw}G_{yw} \ \ge\
 \frac{G^{B\setminus\{w\}}_{xy}}
 {(E_{B\setminus\{w\}}\cosh\sum_{v\sim w,\,v\in B}K_{wv}\sigma_v)^2}.
$$
The finite inequalities in §6 give numerator $>0.0572$ and denominator $<2.055$, whence the bracket is at least $d=0.0278$. We now have **both**
$$
 A^2 C_b\ge g+(n-2)(9/160)d,\qquad G_{xw}G_{yw}\le g-d .      \tag{8}
$$

## 5. The denominator and the continuous parameter interval

Choose $m_0=3/5$, $c=5+2m_0$, $l=2-m_0$, $D=(1+m_0)(5-m_0)$. Then
$$
 D(A+X)(5A-X)=(cA+lX)^2-9(X-m_0 A)^2 .
$$
Put $t_x=1/5$ and $t_v=3/13$ otherwise, the hyperbolic tangents of the chosen fields. For $J=\prod_{v\in W}\cosh b_v$,
$$
 J^2=(25/24)(169/160)^{n-1},\qquad
 (cA+lX)/J=\sum_{T\subseteq W,\ |T|\text{ even}} w_T G_T,
 \quad w_T=c\prod_{v\in T}t_v+l\prod_{v\in T\triangle\{x\}}t_v.   \tag{9}
$$
Here $G_T=E_B\prod_{v\in T}\sigma_v$. The second term in $w_T$ comes from multiplying the odd expansion by $\sigma_x$. All weights are positive.

Use the common finite upper moments $U_T$ from §6, and let $B_0=\sum w_TU_T$. In the $xy$ term the true moment is $g$. For each other $w$ the two separate terms $xw,yw$ have true moments $p,q$ and upper bounds $u,v>0$. By (8),
$$
 v(u-p)+u(v-q)=uv-pq+(u-p)(v-q)\ge uv-g+d.
$$
These pairs of terms are disjoint. The resulting single affine majorant of (9) is
$$
 B(g)=B_0-w_{xy}(U_{xy}-g)-
 \sum_{w\ne x,y}\min\left\{\frac{w_{xw}}{U_{yw}},
            \frac{w_{yw}}{U_{xw}}\right\}(U_{xw}U_{yw}-g+d).  \tag{10}
$$
Each sum over $w$ here runs only over $W\setminus\{x,y\}$. A negative term inside parentheses simply weakens the bound. Keeping that sign avoids any change of slope. For the actual graph $B(g)>0$ by (9).

Let $g_0=0.06042$ for one pin and $0.05988$ for two. For target $r=a,b$ respectively (6) is at least $r$ provided
$$
 D[g+(n-2)(9/160)d] -r J^2 B(g)^2\ \ge\ 0 .                    \tag{11}
$$
The expression is concave in $g$. The two endpoint checks $g=g_0,1$ cover the entire interval and hence every admissible choice of the individual couplings. No interpolation from sampled temperatures is used.

## 6. Finite inputs and verification

Use the lattice ball of radius three in Manhattan distance about $o$, with shells of sizes $6,18,38$. All needed neighbourhoods embed on tori of side at least 8. For a general finite graph it suffices to have the same local geometry with all incident couplings in the box for the radius-three balls about $o$ and the auxiliary sites $w$. In (4) take these neighbourhoods for both assignments of the two opposite arms. The exterior may have arbitrary ferromagnetic edges. These statements include a remote wired vertex by keeping its spin free for even observables.

1. Delete $P$, drop the outside and put every remaining bond at $L$. GKS makes the resulting $xy$ moment a lower bound for $g$. Repeat with each additional $w$ deleted to lower-bound the auxiliary numerator in §4. There are four and eight cases, respectively.
2. For $U_T$, delete $P$ from the radius-three ball, pin the exterior plus and put all remaining internal and outgoing couplings at $H$. These are upper bounds for every even moment of the zero-field punctured graph. Indeed pinning by positive fields and increasing positive couplings increase such moments by GKS. The comparison is applied to the expansion of the **even** tilt and signed trace in (9), before the pin fields on $W$ are applied.
3. Each auxiliary $w$ has five surviving neighbours. For its normalizer restore all removed sites other than $w$, with no extra term in the cosh for the former pin neighbour. Adding those sites and their edges increases the even moments. Center the same upper ball at $w$ with $w$ removed. Apply field $H$ in the cosh on five arms only. Cubic symmetry permits any choice of the omitted arm. This bounds the squared normalizer in (8) by $2.054960537$.
4. Conditional on the signs of at most 18 middle-shell sites, every remaining spin is independent. For a site with $k$ minus neighbours among $s$ present neighbours, use the two integer weights $a^{s-k}b^k,b^{s-k}a^k$ with $(a,b)=(3,2)$ for $L$ and $(8,5)$ for $H$. Fixed plus neighbours count towards $s$. A sign insertion takes a difference instead of a sum. For $B_0$ the program evaluates the two tilts and the signed $x$ insertion. Reversing all field factors gives the second tilt. Dividing by the field coshes changes each pair $a,b$ to $2a/(a+b),2b/(a+b)$. This yields exactly the normalized sum (9).
5. The second implementation uses a high-temperature parity expansion at $\tanh L=1/5$ for the lower moments and a Walsh transform of the exposed spins for the upper moments. When a site is closed in the elimination its required source parity is enforced. The two scripts have no shared imports beyond the Python standard library.

| Quantity | One pin | Two pins |
|---|---:|---:|
| Floor at $10^9$ of the free $xy$ moment | 60,423,079 | 59,889,235 |
| Smallest floor after another deletion | 57,567,646 | 57,202,343 |
| Floor at $10^9$ of the response bound at $g_0$ | 4,425,836 | 1,331,482 |
| Floor at $10^9$ of the response bound at 1 | 34,905,532 | 9,388,790 |
| Required response on the same scale | 4,425,000 | 1,331,000 |

The table proves (3) via (11). The exact checks also show that discarding the pair corrections or raising either target by $10^{-6}$ would invalidate this particular certificate at its lower test endpoint. Neither test is a counterexample to a stronger theorem.

Run [check.py](check.py) and [independent.py](independent.py) for the [primary](output.txt) and [independent](replay.txt) outputs. The [consequences](consequences.md) address critical behavior. The finite programs check the arithmetic. The inequalities, hypotheses and limiting arguments require mathematical review.

## Appendix. Monotonicity used in the finite comparisons

For nonnegative fields and couplings, spin products have nonnegative expectations by power series expansion. For two copies at the same fields let $D'$ be the disagreement set. The induced models on $D'$ and its complement have doubled couplings and fields zero and twice the original fields respectively. The difference of a monomial between copies is either zero or twice the monomial of the first copy, according to parity on $D'$. The covariance identity as half the mean of a product of differences gives nonnegative covariance for every pair of monomials, by the preceding sign property in each induced model. Differentiating gives GKS monotonicity.

The law of $D'$ has weights $Z_{D'}(2K,0)Z_{(D')^c}(2K,2b)$. Each partition function is log-supermodular in its site set. Adding a site contributes a factor 2 followed by interpolation of its field and incident bonds from zero. The logarithmic derivative is a nonnegative sum of spin moments. Enlarging the old set increases the common terms by GKS and adds nonnegative terms. This proves increasing increments of the log partition function. Complementation preserves log-supermodularity, so the disagreement set is associated by FKG.

The truncated two-point function is the expectation of $2\mathbf1_{\{x,y\}\subseteq D'}\langle\sigma_x\sigma_y\rangle_{D',2K,0}$, an increasing function of $D'$ independent of the fields. The logarithmic derivative of its unnormalized mixing weight in $b_z$ is $2\mathbf1_{z\notin D'}\langle\sigma_z\rangle_{(D')^c,2K,2b}$, a decreasing function. Their covariance is nonpositive. This gives the asserted GHS monotonicity, including plus pins by limits.
