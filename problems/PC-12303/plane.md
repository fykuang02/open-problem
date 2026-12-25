# From real running couplings to a complex disk

This supplies the two plane bounds in [the uniform estimate, Section 1](uniform.md). We use the shell matrices, symmetries and normalization in [Giuliani, Mastropietro and Toninelli (GMT), Section 6](https://arxiv.org/pdf/1406.7710v4#page=46), at zero mass and without sources. Equation numbers for GMT refer to arXiv:1406.7710v4. The only infinite-trajectory estimate we take as an input is their [Proposition 10, (6.77)–(6.78)](https://arxiv.org/pdf/1406.7710v4#page=65) restricted to small **positive real** bare coupling $\lambda$. Namely, the actual running quartic $\lambda_h$ in (6.49) is real there and
$$
 |\lambda_h-\lambda_{-\infty}(\lambda)|
       \le C\lambda^2 2^{\theta h},\qquad \theta>0.
 \tag{P1}
$$
We use the infinite-plane, massless recursion as described just before that proposition. At the initial scale $\lambda_0=-32(e^\lambda-1)$ by GMT (6.50). Consequently the continuous function $\lambda_{-\infty}(\lambda)=-32\lambda+O(\lambda^2)$ covers a one-sided interval ending at zero. No bound on a wave function exponent at complex coupling is used.

The proof has two steps. Prescribing the quartic separately at each scale makes the remaining recursion contract after a fixed number of steps. The effect of older inputs on the increment of the quartic then decays exponentially. For constant prescribed input the increment is exponentially small on a real segment by (P1), and we transfer this estimate into a small complex disk by interpolation.

## 1. The plane recursion with prescribed quartic

**Scope of (P1).** We use [GMT Proposition 10, (6.77)–(6.78)](https://arxiv.org/pdf/1406.7710v4#page=65) for the solution of (6.53) of the isotropic nearest-neighbor plaquette model on the infinite plane with their cutoffs, localization and initial data. We take $0<\lambda<\lambda_*$ real, with $\lambda_*$ small enough for that proposition, and set all sources to zero. In GMT notation the initial data are
$$
 (\lambda_0,Z_0,m_0(0),Z^{(1)}_0,Z^{(2)}_0)
 =(-32(e^\lambda-1),1,m,1,1).
$$
Only the first two recursions are needed. By [Remark 14 following (6.53)](https://arxiv.org/pdf/1406.7710v4#page=54) they close on the quartic and wave function history. The projection $\mathcal P_0$ in (6.10)–(6.11) evaluates kernels at $m=0$, and the $\mathcal P_1$ term is proportional to $m$. Starting with $m_0(k)=m\cos k_1$, (6.39) and Remark 13 then give $m_h(k)=\sigma_h=0$ at zero mass. Source vertices carry a source factor throughout. The first two beta functions are independent of $m$, as explicitly recalled just before Proposition 10. For any finite number of steps one can therefore take $m>0$ so small that the massive stopping scale lies below those steps and use the very same first two coordinates at $m=0$. This identifies every finite prefix, with the same constants in (P1) and a single $0<\theta<1$. No mass ratio is evaluated at $m=0$ and no last massive integration is used. The conditional estimates (6.66)–(6.67) of GMT §6.2 are not additional assumptions on a complex orbit here.

Thus (P1) is used only for that real plane trajectory. In particular the value at $h=0$ in (P1) gives $\lambda_{-\infty}=-32\lambda+O(\lambda^2)$. Reality follows from GMT Claim 1 and continuity from Proposition 10. The complex estimates below are needed also for prescribed histories, for which we use no assertion of Proposition 10.

**Coordinates.** Perform the three integrations $h=0,-1,-2$ of [the uniform estimate, §§1, 2 and 5](uniform.md). Set $h_0=-3$ and start with the resulting nonscalar potential smoothed by $P_{-3}$ on its external legs. It is analytic and $O(|\lambda|)$ in any specified fixed field weight and moment norm after decreasing the disk. Write $h=h_0-i$, $r=2^{-h}$, $i=0,1,\ldots$, and use
$$
 q_h=\sqrt{rZ_h}\,\psi^{(\le h)},\qquad
 \|W\|_{r,A}=N_r(W)+N_r^{[2]}(W).
$$
In the GMT order and phases of uniform.md §5 use the inverse transform $e^{-ik\cdot x}$, put $\int_k=\int_{[-\pi,\pi]^2}d^2k/(2\pi)^2$ and set
$$
 H_{\gamma\gamma'}(k)=\delta_{\gamma\gamma'}
 \big(-i\sin k_1+(-1)^{\gamma+1}\sin k_2\big).
$$
Our local parts are $z(W)K_r$ and $l(W)J_r$, where
$$
 K_r(q)=-r^{-1}\int_k\widehat q_{-k}^{\,T}H(k)\widehat q_k,\qquad
 J_r(q)=r^{-2}\sum_x q_{x,1}q_{x,2}q_{x,3}q_{x,4}.
$$
Indeed, the slow fields in (6.10)–(6.11) are moved to a common point while the node characters stay at their original sites. For a translation by $u$ the character of species $\gamma$ is $e^{ip_\gamma\cdot u}$. With the first leg anchored and displacements $a_j$, the product of characters in a sector of zero total node shift is $\prod_j e^{ip_{\gamma_j}\cdot a_j}$. We include these signs in the reduced kernel before taking the value or first derivative at zero slow momenta. In (6.10) the centered difference on a slow field has multiplier $-i\sin k_j$. Thus the linear Taylor term uses the full sine in place of $k_j$, as in (6.17).

By the support check in uniform.md §1 the two-field term is diagonal and antisymmetry kills its constant. In the unphased node basis the two reflections of [(M5)](matching.md) flip the corresponding label bit and reverse the corresponding slope. At $00$ the quarter turn requires the linear form $f$ to satisfy $f(Tk)=if(k)$, so $f$ is proportional to $k_1+ik_2$. These laws fix all slopes up to one scalar. Converting to the GMT phases gives precisely the line spanned by $K_r$ in [(6.19)–(6.21)](https://arxiv.org/pdf/1406.7710v4#page=49). A local product of four fields requires four different labels by antisymmetry and gives the line spanned by $J_r$ in (6.22). These symmetries are complex linear, also for trial histories. The square cutoffs, Gaussian contractions and both local insertions respect them.

Use the polynomial coefficients in this basis, including all permutations of Grassmann factors. The unscaled slope of the quadratic kernel is bounded by $C r^{-1}\|W\|_{r,A}$, since differentiation costs at most one displacement and $t\le 1+t^2$ for $t\ge0$. The quartic constant is bounded by $C r^{-2}\|W\|_{r,A}$. The displayed factors of $r$ in $K_r,J_r$ therefore give bounded linear coordinates. For bounded local representatives evaluate these two polynomials on $P_h q$. The smoothing kernels have bounded absolute sum with the rescaled second moment. A centered difference on one such kernel gains $C/r$ by rescaling its sine multiplier. This yields uniform bounds for the smoothed local terms, and the plateau leaves their coordinates unchanged.

**Prescribed recursion.** Let $W_i$ denote the incoming potential and set $z=z(W_i)$, $l=l(W_i)$. For prescribed $b_i\in\mathbb C$ the interaction to be integrated, still expressed in $q_h$, is
$$
 W_i-zK_r-lJ_r+(1+z)^2 b_i J_r .
$$
The $zK_r$ term is absorbed into the Gaussian as in uniform.md §2. Integrate the shell, remove the scalar and smooth the new external legs with $P_{h-1}$. This defines $W_{i+1}$. The kinetic coefficient is always computed from the input. On setting
$$
 b_i=B(W_i)=\frac{l(W_i)}{(1+z(W_i))^2}
$$
the two quartic corrections cancel. The resulting update is (6.46)–(6.51), so $B(W_i)=\lambda_{h_0-i}$ on the actual orbit. In using the real trajectory in §4, (P1) first ensures smallness of the prescribed $b_i=\lambda_{h_0-i}$. The bounds of §§2–3 then apply to that prescription. Equality to the actual recursion follows inductively at each finite step from the initial data and the cancellation above. This argument requires no prior uniform complex bound on $Z_h$.

## 2. Contraction over a fixed number of steps

Write $s_j=2^jr$, $D=2^d$ and $R=Dr$. We prove that the map $G_r$ of $d$ successive prescribed steps satisfies
$$
 \|G_r(U,b)-G_r(V,b)\|_{R,A}\le \tfrac12\|U-V\|_{r,A}
 \tag{D1}
$$
on a fixed ball and a fixed polydisk of $b=(b_0,\ldots,b_{d-1})$. Indices here start afresh at each block. The domain, the bound on the analytic map and the choice of $d,A$ are uniform in the starting scale.

### 2.1. Kernel space and smoothing

Use the convention of [the uniform estimate](uniform.md), with no factorial in the monomial sum. Let $\mathbf c=(c_1,\ldots,c_p)$ be the node labels in $\{0,1\}^2$, in the species basis of Section 1. Write $y_1=0$ and
$$
 U_{\mathbf c}(x,x+y_2,\ldots,x+y_p)
    =\epsilon_{\mathbf c}(x)w_{\mathbf c}(y),\qquad
 \epsilon_{\mathbf c}(x)=(-1)^{x\cdot\sum_i c_i}.
$$
The constant rephasings and all signs depending on relative positions are included in $w$. Put $\delta(y)=\operatorname{diam}\{0,y_2,\ldots,y_p\}$. At scale $s$ and field weight $F\ge1$ the space $E_{s,F}$ has norm
$$
 \|U\|_{s,F}=s^2\sum_{p\ge2,\ p\ {\rm even}}F^p
    \sum_{\mathbf c,y}|w_{\mathbf c}(y)|(1+\delta(y)^2/s^2).
$$
Take the closed complex subspace of this weighted $\ell^1$ space with antisymmetry and the square symmetries of Section 1. Reanchoring at any leg preserves absolute sums and diameters. Degree and diameter truncations preserve these conditions and give a dense set of kernels with bounded degree and relative range. Kernels may be defined on all lattice positions. Only their low momentum restrictions enter the steps. Degree projections have norm at most one and the norm is the sum of the homogeneous norms. The scalar shell multipliers and smoothings respect the square symmetries. At zero mass each contracted pair has equal labels and hence trivial combined translation character. Gaussian integration therefore preserves the stated covariance, and the logarithm and the two symmetry-invariant local adjustments preserve this subspace as well.

Denote by $S_s$ convolution with the inverse Fourier transform of the cutoff $P_h$ at $s=2^{-h}$. Use the same letter for its kernel. In the low scales in question $P_h(k)=p_*(sk)$ on the principal zone, where $p_*$ is smooth and compactly supported in $|k|\le3\pi/4$ and equals one on $|k|\le5\pi/8$. This includes the shell support in the plateau, and $P_hP_{h-1}=P_{h-1}$. Define the continuous extension $S_s(t)=s^{-2}\check p_*(t/s)$ by Fourier inversion on $\mathbb R^2$. For $|\nu|\le3$,
$$
 \sup_{u\in\mathbb R^2}\sum_{x\in\mathbb Z^2}
 (1+|x+u|^2/s^2)|\partial^\nu S_s(x+u)|
       \le M_\nu s^{-|\nu|}.
 \tag{D2}
$$
Indeed $\partial^\nu\check p_*$ is Schwartz, and an annulus $n\le|x+u|/s<n+1$ contains at most $C(n+1)^2s^2$ points, uniformly in $u$. Fix $M\ge\max(1,M_0)$.

In this space
$$
 |z(U)|\le C F^{-2}\|U\|_{s,F},\qquad
 |l(U)|\le C F^{-4}\|U\|_{s,F}.
$$
The first derivative costs at most $s$ times the weighted absolute sum and the reference slope has size $1/s$. The quartic value is divided by a reference coefficient of order $1/s^2$. The constants include conversion between antisymmetrized coefficients and the ordered monomials. Write $\bar K_s=K_s(S_s q)$ and $\bar J_s=J_s(S_s q)$. Then
$$
 \|\bar K_s\|_{s,F}\le C F^2,\qquad
 \|\bar J_s\|_{s,F}\le C F^4 .
$$
For the first inequality use the factor $1/s$ in $K_s$ and the centered unit difference on a smoothed leg, bounded by $C/s$ by integrating (D2) along a unit segment. Shifting the weight by at most one changes it by a bounded factor. For the second inequality the factor is $1/s^2$. In both cases, after fixing one output leg, sum the center and the other output positions independently using (D2). The output diameter is at most twice the largest distance to the center. Smoothing leaves both local coordinates unchanged by the plateau.

### 2.2. The analytic map with independent scalar parameters

Consider $m$ steps, where $m=1$ or $d$, with $R_m=2^mr$. Temporarily regard $z_j,u_j$ as independent scalars. At step $j$ add
$$
              -z_j\bar K_{s_j}+u_j\bar J_{s_j}
$$
to the interaction. Use the shell covariance with parameter $z_j$ of [the uniform estimate, Section 2](uniform.md), and $\alpha_j=[2(1+z_j)]^{-1/2}$ with positive root at zero. Set $z_*=1/4$. The shell bounds hold on a neighborhood of $|z_j|\le z_*$ by the same denominator estimate, and on this closed disk $|\alpha_j|\le a_0=[2(1-z_*)]^{-1/2}=\sqrt{2/3}<1$.

For independent shells $\xi_j$ set
$$
 Q_j=\sum_{n=j}^{m-1}\Big(\prod_{k=j}^{n-1}\alpha_k\Big)\xi_n
              +\Big(\prod_{k=j}^{m-1}\alpha_k\Big)S_{R_m}q'.
$$
The output is the nonscalar part of the connected expectation
$$
 \log\mathbb E\exp\left\{U(Q_0)+
     \sum_{j=0}^{m-1}\big[-z_j\bar K_{s_j}(Q_j)
                             +u_j\bar J_{s_j}(Q_j)\big]\right\}.
 \tag{D3}
$$
Here $\bar K_{s_j}(Q_j)$ means evaluation of the already smoothed vertex on $Q_j$, and likewise for $\bar J$. Each earlier smoothing acts as the identity on every later shell and final external support. With scalar parameters held fixed, exponentiating each intermediate logarithm and integrating the next shell gives (D3). Dropping a scalar only multiplies the next expectation by a scalar, which disappears from the nonscalar logarithm. The identity holds coefficientwise by the connected Wick expansion. For bounded vertex degrees and any fixed number of vertices, a connected contraction has an absolutely summable rooted expansion by the tree bounds below, so regrouping it by shells on the plane is legitimate. The bounds also extend the identity to small general inputs by density and convergence.

We give the convergence estimate from $E_{r,F}$ to $E_{R_m,F'}$. The covariance between any two fluctuating parts of the $Q_j$ is a sum over common shells. Its absolute sum with weight $1+|x|^2/r^2$ is at most $C_m r^2$ by the uniform shell decay and $s_j/r\le2^m$. The Gram vectors have norm bounded by $C_m$ by direct sum over the shells with the appropriate products of $\alpha_k$ on the two sides. These bounds survive the tree interpolation in [GMT Lemma 3, (6.59)](https://arxiv.org/pdf/1406.7710v4#page=59), by tensoring the Gram vectors with the interpolation unit vectors. Thus the interpolated Pfaffian costs at most a constant per remaining contracted leg by $|\operatorname{Pf}M|^2=|\det M|$. The formula applies to the joint field by treating the starting scale of a suffix as an extra index. It is algebraic in the covariance entries. Equivalently, for each choice of external legs put the remaining legs in one Gaussian Pfaffian with cross-vertex entries multiplied by interpolation variables. The connected part selects the spanning trees in the forest interpolation formula, one differentiation per tree edge. Each differentiation selects its two legs and leaves a Pfaffian minor. External Grassmann factors supply only ordering signs, including when the number of internal legs at a vertex is odd.

For a tree with $v$ vertices fix an output leg and root at its vertex. Let $\delta_i$ be the vertex diameters, $L_e$ the tree line lengths and $t_f$ the external smoothing displacements. If $\delta'$ is the output diameter, then
$$
 \delta'\le\sum_i\delta_i+\sum_e L_e+2\max_f |t_f|.
$$
Cauchy–Schwarz bounds $1+(\delta'/R_m)^2$ by $C v$ times the product of the factors $1+(\delta_i/r)^2$, $1+(L_e/r)^2$ and $1+(|t_f|/R_m)^2$ over the respective objects. In fact the product dominates one plus the sum of squares. This requires only a second moment on each vertex. Sum successively in relative coordinates, entering each child at its attachment leg. The displacement of the anchored output from the root supplies the common translation sum. Each input vertex costs its weighted norm divided by $r^2$, each tree edge at most $C_m r^2$, and normalization at the output multiplies by $R_m^2$. The resulting scale factor is $4^m$. For an auxiliary vertex at $s_j$, replacing its diameter units by $r$ and its norm factor by $r^2$ costs at most a fixed $m$-dependent constant. Its degree is at most four, hence all leg choices and output weights cost only a fixed constant times $|z_j|+|u_j|$, apart from the $r^{-2}$ just counted.

At an ordinary input vertex of degree $p$ with $l\le p$ incident tree edges, the possible ordered choices of tree legs number $(p)_l=p!/(p-l)!$. There is no term for $l>p$. After dividing by $F^p$, the leg sum is bounded by
$$
 (p)_l(C_m/F)^l\gamma^{p-l},\qquad
 \gamma=M a_0^m F'/F+C_m/F .
 \tag{D4}
$$
Each external leg from $Q_0$ uses the full product of $m$ rescalings and one final smoothing. All other legs use the tree or Pfaffian bounds. If $\gamma\le3/4$, (D4) is at most $l!C_m'{}^{\,l+1}$ by summing $\binom{p}{l}\gamma^{p-l}$ over $p\ge l$. The same assertion with an enlarged constant absorbs a fixed polynomial in $p$ by slightly increasing $\gamma$ within $(0,1)$. Antisymmetrization is an average of isometries. Summing $\prod_i l_i!$ over labelled trees for $v\ge2$ gives
$$
 (v-2)!\sum_{\substack{l_i\ge1\\\sum_i l_i=2v-2}}\prod_i l_i
       \le v! C^v
$$
by the Prüfer count and the series $\sum_{l\ge1}l x^l=x/(1-x)^2$ at $x=1/2$. For $v=1$ use the Gaussian Pfaffian directly with $l=0$. The cumulant denominator $v!$ and absorption of $Cv$ into an exponential now give the following bound for the norm of the entire $v$-vertex term
$$
 \left[C_{m,F,F'}\left(\|U\|_{r,F}
                     +\sum_j(|z_j|+|u_j|)\right)\right]^v.
 \tag{D5}
$$
All constants are independent of $r$.

This is a bound in the target Banach space. To see holomorphy there, distinguish the ordinary input slots before setting them equal. The same proof bounds each multilinear coefficient by the product of the corresponding input norms times a constant, uniformly on the small scalar disks. For finite degree and range in each slot, the sums defining a coefficient are locally normally convergent in the weighted norm by the smooth shell decay, (D2) and rooted summation. The individual Wick products are analytic in the scalars by the covariance formula and the analytic square root. Gram factorizations are used only in estimates. Approximate arbitrary slots by truncations. Multilinear continuity gives locally uniform convergence in the scalar variables. Cauchy's formula in those variables now bounds the Taylor coefficients in multilinear operator norm, by taking the supremum over unit input slots. This proves joint Banach holomorphy of each vertex term. On a sufficiently small ball and polydisk (D5) gives normal convergence of their sum and uniform Cauchy bounds on smaller domains.

### 2.3. Feedback of local coordinates and the derivative

Suppose $M a_0^d<1/2$. Fix $H_{\rm w}\ge\max(1,2Ma_0)$ and require
$$
 A\ge A_0,\qquad A_0\ge H_{\rm w}^d\max(1,4C_1,4C_d),
 \tag{D6}
$$
with the constants of (D4). First compute the successive potentials $V_j$ and scalar adjustments by the one-step maps at weights $F_j=A/H_{\rm w}^j$. For $V_0=U$ the rule is
$$
          z_j=z(V_j),\qquad u_j=(1+z_j)^2 b_j-l(V_j).
 \tag{D7}
$$
For $m=1$, $F=F_j$, $F'=F_{j+1}$, (D4) has $\gamma\le3/4$. The functional bounds and (D5) give a uniform analytic neighborhood for this finite composition. More explicitly, if $x_j=\|V_j\|_{s_j,F_j}+\|b\|_\infty$ is below a fixed threshold, then $|z_j|+|u_j|\le C x_j$ and $x_{j+1}\le C' x_j$ with $C'\ge1$ chosen over the finitely many weights. Thus $x_0$ can be chosen small enough to stay below the threshold for all $d$ steps and to keep the sum of all scalar sizes in the domain of (D5) for $m=d$.

Now use (D3) with these scalars, $m=d$ and $F=F'=A$. Again $\gamma\le3/4$. This gives the actual composition $G_r$ in the stronger output space $E_{R,A}$, bounded and analytic there uniformly in $r$. Equality first holds in $E_{R,F_d}$ by the fixed-scalar composition identity applied pointwise. The embedding $E_{R,A}\hookrightarrow E_{R,F_d}$ is injective. No inverse bound for this embedding is used.

Put $\mathcal P_s V=z(V)\bar K_s+l(V)\bar J_s$. At $(U,b)=(0,0)$ the input derivative is
$$
 \begin{aligned}
 \mathcal T_r&=\partial_U G_r(0,0)=\mathcal L_{s_{d-1}}\cdots\mathcal L_{s_0},\\
 \mathcal L_s V
   &=\left[\mathbb E_{z=0}
      \big((I-\mathcal P_s)V\big)
                 \big(\xi+2^{-1/2}S_{2s}q'\big)\right]_{\ge2}.
 \end{aligned}
 \tag{D8}
$$
Here the brackets discard the scalar and the expectation is normalized. At the origin every unvaried interaction is zero. Differentiating a covariance or a field rescaling in a term with an interaction gives zero there. Normalization changes alone are scalar. In (D7) the variation of $(1+z_j)^2 b_j$ with respect to $U$ vanishes when $b=0$, whereas the other two adjustments give exactly $-\mathcal P_s V$ on the incoming variation. The chain rule gives (D8) in the reduced weights, and injectivity identifies the kernels with the derivative of the grouped analytic map at weight $A$.

Let $\pi_p$ project onto degree $p$. For input degree $p$ and output degree $q$, the block is the sum over all even paths
$$
 p=p_0\ge p_1\ge\cdots\ge p_d=q\ge2
$$
of products, in chronological order acting from the right, of
$$
 \pi_{p_{j+1}}\mathcal L_{s_j}\pi_{p_j}.
$$
Indeed $\mathcal P_s$ preserves degree or gives zero, and Wick pairing removes two legs at a time. If the path reaches degree four after one or more contractions, the next step subtracts the local quartic of that contribution, including its effect on subsequent contractions to degree two. Upon reaching degree two, the next step likewise subtracts its kinetic coordinate. These assertions follow from linearity of (D7) at the origin in the incoming variation. At the final output there is no further subtraction. Every path containing a strict decrease stays strictly below the original degree afterwards. We will bound *all* such paths together by the full analytic estimate at $A_0$.

On the degree-preserving path all legs are external. A degree-four input has zero quartic coordinate immediately after its first subtraction. A degree-two input has zero linear coordinate after the first subtraction. Subsequent field multipliers are constant near zero momentum and cannot regenerate those coordinates. Earlier smoothings disappear by the plateau condition. Consequently this path consists just of the initial subtraction, smoothing at $R$ and the field factor $D^{-p/2}$. For $p\ge6$ it has no subtraction. The ratio of the volume factors in the norms is $D^2$.

### 2.4. Position bounds for the degree-preserving path

Fix the first output leg at $u_1=0$ and let $u=(0,u_2,\ldots,u_p)$ be the output positions. Before multiplication by $D^{-p/2}$, the contribution of a single relative input configuration to the unrestricted smoothed kernel is $w_{\mathbf c}(y)$ times
$$
 \Phi_{\mathbf c}(y;u)=
   \sum_{x\in\mathbb Z^2}\epsilon_{\mathbf c}(x)
          \prod_{j=1}^p S_R(x+y_j-u_j).
 \tag{D9}
$$
Use the continuous extension in (D2) for real shifts of $y_2,\ldots,y_p$, keeping $y_1=0$. Only the smooth factors are shifted. In particular no derivative acts on a lattice character.

For clarity the reduced Fourier dependence of (D9), in the convention $q(x)=\int e^{-ik\cdot x}\widehat q(k)\,d^2k/(2\pi)^2$, consists of the external cutoffs times $\exp(-i\sum_j k_j\cdot y_j)$ on
$$
                   \sum_j k_j=\pi\sum_j c_j\pmod {2\pi}.
$$
For a real shift this follows by taking the Fourier series in $u_j$ of each shifted kernel before anchoring. Its continuous Fourier support is strictly inside the principal zone, so sampling yields just the indicated phase on that support. Summation over $x$ imposes the displayed conservation law. If the label sum is nonzero mod two, some component of a conserving sum must have magnitude at least $\pi$. For $p=2,4$ the support gives $\sum_j|k_j|\le 4(3\pi/4)/R\le3\pi/8<\pi$, since $r\ge8$. Such tuples give zero, including for the shifted kernels. For matching tuples the character is one, and ordinary zero-sum momentum conservation holds in these degrees.

For a fixed tuple write
$$
 |f|_R=\sum_{u_2,\ldots,u_p}(1+\delta(u)^2/R^2)|f(u)|,\qquad
 a=\max_j |y_j|.
$$
For every multi-index of the relative shifts of total order $0\le|\nu|\le3$,
$$
 |\partial_y^\nu\Phi_{\mathbf c}(y;\cdot)|_R
   \le C^p R^{-|\nu|}(1+a^2/R^2).
 \tag{D10}
$$
Indeed, with $v_j=x+y_j-u_j$, $\delta(u)\le 2a+2\max_j|v_j|$. The weight is bounded by $C(1+a^2/R^2)\prod_j(1+|v_j|^2/R^2)$. Sum in $x$ for $v_1$ and, for each $x$, independently in $u_j$ for $j\ge2$. Apply (D2) to the differentiated factors and the other factors separately. The same Schwartz bound on compact sets of shifts justifies differentiation in this weighted $\ell^1$ norm. At $p\ge6$ the zeroth-order bound and $a\le\delta(y)$ already give block norm at most $C^pD^{2-p/2}$.

**Four fields.** Replacing every $y_j$ by zero evaluates the reduced coefficient at zero momentum before external smoothing. After summing with $w_{\mathbf c}$, repeated labels give zero by antisymmetry. For the ordered GMT labels $\mathbf c_*=(00,10,11,01)$ in the phased basis, the coefficient is
$$
 r^{-2}l(U)=\sum_{\pi\in\mathfrak S_4}\operatorname{sgn}(\pi)
                      \sum_y w_{\pi\mathbf c_*}(y)
              =4!\sum_y w_{\mathbf c_*}(y).
$$
The second equality uses antisymmetry and reanchoring with trivial character. Thus the permutations of the four distinct labels give exactly $l(U)J_r$ with its legs smoothed at $R$. Any earlier smoothing on this local term has disappeared. Thus it suffices to bound
$$
                  \Phi_{\mathbf c}(y)-\Phi_{\mathbf c}(0).
$$
For $a\le R$ integrate the directional derivative along $t y$, $0\le t\le1$. By (D10) its norm is at most $C a/R$. For $a>R$ adding the norms of the two terms gives $C(1+a^2/R^2)\le 2C a^2/R^2$. Relative to $1+\delta(y)^2/r^2$ these bounds are respectively at most $C/D$ and $C/D^2$, by $t/(1+t^2)\le1$ for $t=a/r$ in the first case. The basic factor $D^{2-4/2}$ is one.

**Two fields.** The matching labels are equal. For each such pair $w(y)=-w(-y)$ by antisymmetry and the trivial character, where $y=y_2$. Consequently $\sum_y w(y)=0$. With momenta $(-k,k)$ the linear term is $-i\sum_\ell k_\ell\sum_y y_\ell w(y)$. In the phased basis, number the labels by $\gamma=1,\ldots,4$ in the order $\mathbf c_*$. The square symmetries in [the comparison proof, Section 2](matching.md) and the fixed rephasing of Section 1 give, writing $w_\gamma$ for the equal-species pair,
$$
 -i\sum_{\ell=1}^2\sin k_\ell\sum_y y_\ell w_\gamma(y)
      =-\frac{z(U)}{r}\big(-i\sin k_1+(-1)^{\gamma+1}\sin k_2\big).
$$
Indeed the two linear coefficients are the first derivatives of the reduced kernel in the order $(-k,k)$, which define $z(U)$ by comparison to $K_r$. Replacing each $k_\ell$ by $\sin k_\ell$ preserves these derivatives. This is the coefficient of $z(U)K_r$ in the monomial convention without a prefactor $1/2$. The centered unit difference
$$
 B_\ell=\tfrac12\big(\Phi_{\mathbf c}(e_\ell)-\Phi_{\mathbf c}(-e_\ell)\big)
$$
has multiplier $-i\sin k_\ell$ times the two final cutoffs, in precisely this order of momenta. Thus after summing against the input it suffices to bound
$$
        E(y)=\Phi_{\mathbf c}(y)-\Phi_{\mathbf c}(0)
                                    -\sum_{\ell=1}^2 y_\ell B_\ell.
$$
For $a=|y|\le R$, Taylor's integral remainder along $t y$ and (D10) give
$$
 \left|\Phi_{\mathbf c}(y)-\Phi_{\mathbf c}(0)
             -\sum_\ell y_\ell\partial_\ell\Phi_{\mathbf c}(0)\right|_R
       \le C a^2/R^2 .
$$
Also $B_\ell=\tfrac12\int_{-1}^1\partial_\ell\Phi_{\mathbf c}(t e_\ell)\,dt$. The linear term in $t$ integrates to zero, so that
$$
 |B_\ell-\partial_\ell\Phi_{\mathbf c}(0)|_R
 \le \tfrac14\int_{-1}^1 t^2\,dt\,
       \sup_{|t|\le1}|\partial_\ell^3\Phi_{\mathbf c}(t e_\ell)|_R
 \le C/R^3 .
$$
This yields $|E(y)|_R\le C(a^2/R^2+a/R^3)\le C'a^2/R^2$ for integral $y$, since either $a=0$ or $a\ge1$.

For $a>R$ use the same centered difference itself. Its integral representation and (D10) at $|t|\le1$ give
$$
             |B_\ell|_R\le \tfrac12\int_{-1}^1
                  |\partial_\ell\Phi_{\mathbf c}(t e_\ell)|_R\,dt
                       \le C/R .
$$
Therefore $|E(y)|_R\le C(1+a^2/R^2+a/R)\le C'a^2/R^2$ also in this range. Dividing by $1+a^2/r^2$ gives $C'/D^2$. With the basic factor $D^{2-2/2}=D$ the block norm is at most $C'/D$. Both low-degree estimates use only the second moment of the input.

### 2.5. Choice of constants and passage to a ball

We specify the order, including how the small disks in Sections 3–5 enter.

1. Fix the cutoffs, $z_*,a_0,M,H_{\rm w}$ and the constants in (D10) first. Choose $d$ large enough that $M a_0^d<1/2$ and
   $$
       \max\left(C_*/D,\ \sup_{p\ge6,\ p\ {\rm even}}
                              C^p D^{2-p/2}\right)<1/8
   $$
   with $C_*$ covering both low degrees. For $D>C^2$ the supremum is $C^6/D$. This fixes $d$ independently of the field weights. The resulting bound on the block diagonal operator is below $1/8$ at every weight, by additivity of the norm over degrees.

2. Choose $A_0$ satisfying (D6). The grouped analytic bound at $A_0$ gives, by Cauchy's formula along input lines, a finite uniform bound $M_T$ on $\|\mathcal T_r\|_{E_{r,A_0}\to E_{R,A_0}}$. The operators on inputs of finite degree and range agree for all admissible weights by (D8). For homogeneous $U_p$ and $A\ge A_0$, the strict degree decreases satisfy
   $$
   \begin{aligned}
    \sum_{q\le p-2}\|\pi_q \mathcal T_rU_p\|_{R,A}
     &=\sum_{q\le p-2}(A/A_0)^q\|\pi_q \mathcal T_rU_p\|_{R,A_0}\\
     &\le M_T(A_0/A)^2\|U_p\|_{r,A}.
   \end{aligned}
   $$
   This uses the norm of the full derivative at $A_0$, so all intermediate subtractions in (D8) are included. Summing over $p$ and using density proves the bound for the entire strictly degree-lowering operator, independently of the ordering used to display the triangular matrix.

3. Choose the final $A\ge A_0$ so that $M_T(A_0/A)^2<1/8$. To obtain a particular weight $A_{\rm req}$ also at intermediate scales, impose $A\ge H_{\rm w}^d A_{\rm req}$ now. Then $\|\mathcal T_r\|_{E_{r,A}\to E_{R,A}}<1/4$. Constants and analytic neighborhoods at the final weight may depend on this choice.

4. Fix the ball and a preliminary disk. The maps at this $A$ are uniformly bounded on a common neighborhood in $\|U\|_{r,A}+\|b\|_\infty$. Cauchy estimates on a smaller neighborhood bound all second derivatives by a constant $C_2$ independent of $r$ (apply the two-variable formula in any two unit directions). Choose a closed input ball of radius $\delta>0$ and a closed history polydisk of radius $\eta>0$ whose product lies in that smaller neighborhood, with $C_2(\delta+\eta)\le1/4$. Integration of the derivative along segments gives (D1). On this product set $\|G_r(0,b)\|_{R,A}\le C_b\|b\|_\infty$ since $G_r(0,0)=0$. The finitely many initial integrations give $\|W_0\|_{r_{\rm init},A}\le C_{\rm init}|\lambda|$ on some fixed disk. Choose $\tau>0$ with $2\tau$ inside that disk, $2\tau\le\eta$ and $2\tau\max(C_b,C_{\rm init})\le\delta/2$. Then $|\lambda|,\sup_j|b_j|\le2\tau$ keep every grouped iterate in the ball by (D1), and all intermediate potentials obey Section 2.3. The estimates for $B$ use $|z|\le z_*<1$. This supplies a fixed domain of boundedness before proving (P2) on the smaller polydisk of radius $\tau$.

5. Fix the constants of (P2) and its radial Schwarz estimate on disks of radii at most $\tau/2$. Use (P1) on a fixed sufficiently small positive real interval with the bare coordinate and all running quartics in the preliminary disk of radius $\tau/2$. This is the interval used in Section 4. Fix $r_0$, the interpolation constants, $\rho_2$ and then $\rho_3<\sigma<1$ as in Sections 4–5. These choices are independent of the closing radius $e$. In Section 5 take constants $C,C_0$ independent of $e$ so that the forcing term is at most $C_0e^2\rho_3^i$ and the convolution coefficient at most $Ce$. Choose $0<e\le\min(\tau/2,r_0/2)$ with
   $$
        Ce\sum_{l\ge1}(\rho/\sigma)^l\le1/2,\qquad
        2C_0 e^2/(1-\sigma)\le e/4 .
   $$
   Indeed the induction bound is then $2C_0 e^2\sigma^i$.

6. Only now impose the final coupling bound. For $|b_0|\le C_{\rm in}|\lambda|$ on the initial disk, take $|\lambda|\le e/[4\max(1,C_{\rm in})]$. The initial value and total variation then sum to at most $e/2$. Further decreases of the coupling disk, for instance for higher spatial moments in [the uniform estimate, Section 3](uniform.md), do not alter any previous choice.

## 3. Dependence of the increment on the past

Small enough $|\lambda|,\sup_i|b_i|$ keep all grouped outputs inside this ball. Indeed the initial norm is $O(|\lambda|)$, and the image of zero under a group costs at most $C\sup|b_i|$ by analyticity. Intermediate outputs are uniformly small at the reduced weights. In particular the functions
$$
              H_i(\lambda,b_0,\ldots,b_i)=B(W_{i+1})-b_i
$$
are holomorphic and uniformly bounded on a fixed polydisk. Their partial derivatives there, on a slightly smaller disk, satisfy for some $0<\rho<1$
$$
 |\partial_\lambda H_i|\le C\rho^i,\qquad
 |\partial_{b_j}H_i|\le C\rho^{i-j},\quad 0\le j\le i .
 \tag{P2}
$$
An input change at a given coordinate is bounded at its own group by Cauchy, contracted by $1/2$ for every intervening complete group, and multiplied by a bounded constant for the final incomplete group. This proves (P2), for example with $\rho=2^{-1/d}$.

The constant and linear terms of $H_i$ vanish. The first variation of the initial action has degree at most four by (M1). This remains true at every step to first order since all products of two interaction vertices are of higher order. Thus at that order the next local quartic is exactly the prescribed one, with field rescaling compensated by the new $r^2$ in its coordinate. The first variation of the kinetic denominator in $B$ multiplies a quartic vanishing at zero. In particular on a polydisk of small radius $e$ both bounds in (P2) gain an extra factor $C e$. Apply the one-variable Schwarz estimate to each partial derivative along a radial complex line starting at zero, on the original fixed smaller polydisk.

## 4. Constant histories and interpolation

Let $h_i(w)=H_i(0,w,\ldots,w)$, using lowercase $h_i$ for a function here. On the real physical orbit write $w=\lambda_{-\infty}(\lambda)$ and $b_j=\lambda_{h_0-j}$. They are all within the above small disk for sufficiently small positive $\lambda$ by (P1). The orbit is indeed the prescribed recursion by Section 1 and uniqueness at each finite step. Since $H_i=b_{i+1}-b_i$ there, (P1) and (P2) imply
$$
      |h_i(w)|\le C \rho_1^i
$$
for some $\rho_1<1$ on a whole fixed real interval immediately to the left of zero. This follows by summing $C\rho^{i-j}2^{-\theta j}$, enlarging the larger of the two geometric ratios slightly. The bare coordinate contributes $C\rho^i$.

For completeness choose $r_0>0$ small enough that $[-2r_0,-r_0]$ lies in that interval and $|w|\le10r_0$ is in the common disk of boundedness. Interpolate on $m+1$ equally spaced real nodes in the segment. On $|w|\le r_0$ the absolute basis sum is at most
$$
 \sum_{k=0}^m\frac{(3m)^m}{k!(m-k)!}\le (6e_{\rm nat})^m,
 \qquad e_{\rm nat}=\exp(1).
$$
The analytic interpolation remainder, by Cauchy's formula on $|w|=10r_0$ with the nodal polynomial, is at most $C(3/8)^{m+1}$. In fact the distance from each node to that contour is at least $8r_0$ and its distance to the evaluation point is at most $3r_0$. Take $m=\lfloor c i\rfloor$ for small fixed $c>0$, absorbing bounded initial indices into the constant. It follows that $|h_i(w)|\le C\rho_2^i$ on this disk, $\rho_2<1$. Since the first two Taylor terms vanish, the bound on a smaller disk is $C |w|^2\rho_2^i$.

## 5. Closing the complex recursion

Use the actual values $b_i=B(W_i)$ and let $\Delta_i=|b_{i+1}-b_i|$. Initially $b_0=O(|\lambda|)$. As long as the previous history through $i$ and $\lambda$ are in the disk of radius $e$, comparison with the constant history $b_i$ gives
$$
 \Delta_i\le C e^2 \rho_3^i+
     C e \sum_{k<i}\rho^{i-k}\Delta_k,
 \qquad \rho_3=\max(\rho,\rho_2)<1.
$$
Indeed use (P2) with the extra factor, $|b_j-b_i|\le\sum_{k=j}^{i-1}\Delta_k$, and sum the geometric tails. Choose $\rho_3<\sigma<1$ and then $e$ so small that $Ce\sum_{l\ge1}(\rho/\sigma)^l\le1/2$. Induction gives $\Delta_i\le C'e^2\sigma^i$. Take $|\lambda|$ at most a sufficiently small constant times $e$ so the initial value and this summable total keep the entire history in the disk. All finite steps are analytic by construction.

This proves uniform smallness of the actual potentials at the grouped scales, and of their kinetic coordinates at every scale. To obtain any prescribed field weight also at the intermediate scales start the groups at a larger weight to absorb the fixed finite loss. Uniform bounds on a common disk, vanishing at zero, give bounds proportional to $|\lambda|$ on a smaller disk by Schwarz. These are precisely the plane bounds in [the uniform estimate](uniform.md).
