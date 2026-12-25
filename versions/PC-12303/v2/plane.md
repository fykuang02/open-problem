# From real running couplings to a complex disk

This supplies the two plane bounds in [the uniform estimate, Section 1](uniform.md). We use the shell matrices, symmetries and normalization in [Giuliani, Mastropietro and Toninelli (GMT), Section 6](https://arxiv.org/pdf/1406.7710#page=46), at zero mass and without sources. Equation numbers for GMT refer to arXiv:1406.7710v4. The only infinite-trajectory estimate we take as an input is their [Proposition 10, (6.77)–(6.78)](https://arxiv.org/pdf/1406.7710#page=65) restricted to small **positive real** bare coupling $\lambda$. Namely, the actual running quartic $\lambda_h$ in (6.49) is real there and
$$
 |\lambda_h-\lambda_{-\infty}(\lambda)|
       \le C\lambda^2 2^{\theta h},\qquad \theta>0.
 \tag{P1}
$$
We use the infinite-plane, massless recursion as described just before that proposition. At the initial scale $\lambda_0=-32(e^\lambda-1)$ by GMT (6.50). Consequently the continuous function $\lambda_{-\infty}(\lambda)=-32\lambda+O(\lambda^2)$ covers a one-sided interval ending at zero. No bound on a wave function exponent at complex coupling is used.

The proof has two steps. Prescribing the quartic separately at each scale makes the remaining recursion contract after a fixed number of steps. The effect of older inputs on the increment of the quartic then decays exponentially. For constant prescribed input the increment is exponentially small on a real segment by (P1), and we transfer this estimate into a small complex disk by interpolation.

## 1. The plane recursion with prescribed quartic

Take all the finitely many initial steps through a sufficiently negative fixed $h_0$ as in Sections 1 and 5 of the uniform estimate. Here and below scalar terms are removed from the potential. At these initial steps the kinetic coefficient is always the actual one. The finite construction is analytic with all the fixed weight and moment bounds we need. Indeed the one-step kinetic coordinate is a bounded linear functional in the norm with a first position moment, the finite shell tree bound permits a fixed loss of field weight, and the bare interaction is small for any fixed weight on a sufficiently small disk. This inductive construction never requires control over a growing number of steps.

Number the remaining scales by $i=0,1,\ldots$, with $h=h_0-i$, $r=2^{-h}$. In the dimensionless field $q_h$ write
$$
 \|W\|_{r,A}=N_r(W)+N_r^{[2]}(W).
$$
We use the translation and square symmetries of the microscopic model, expressed in the four species. One can use the square-symmetric cutoffs of [GMT, Appendix C](https://arxiv.org/pdf/1406.7710#page=85). In particular the two kinetic and quartic coordinates below are sufficient. The symmetry check in [the comparison proof, Section 2](matching.md) is unchanged by constant rephasings and relabeling of the four species. It also applies to prescribed complex coefficients since the transformations needed for the linear and constant Taylor terms are complex linear. The trial subtractions and additions have these symmetries. For clarity denote the four independent Gaussian summands before the species phases by $\varphi_a$, indexed by the nodes in (M5). Here independence comes from splitting the covariance in GMT (2.20). A summand carries one low cutoff in its covariance, distinct from the two factors on a filtered current line in [the current comparison](currents.md). With $\psi_{\rm GMT}=i\psi$, the tuple in GMT (2.22) is $(i\varphi_{00},-\varphi_{10},\varphi_{11},i\varphi_{01})$. Its ordered product is $\varphi_{00}\varphi_{11}\varphi_{01}\varphi_{10}$. In the convention of the uniform estimate, the local terms of $W$ are
$$
 z(W)K_r,\qquad l(W)J_r .
$$
Here $K_r$ denotes the sine kinetic term in GMT (6.19)–(6.21) at $z_h=1$ and zero mass, transformed along with the Gaussian under the same field and Fourier conventions, with the factor $r^{-1}$ from writing it in $q_h$. The local quartic $J_r$ is $r^{-2}\sum_x q_{x,1}q_{x,2}q_{x,3}q_{x,4}$ in GMT order and phases. The quadratic coordinate is fixed by the first derivative at the origin, the quartic by the value at the origin. They are uniformly bounded linear functionals in $\|\cdot\|_{r,A}$. For example the derivative of the reduced two-field kernel costs one displacement, hence at most $Cr^{-1}\|W\|_{r,A}$, and its kinetic multiplier has slope of order $r^{-1}$. The local terms themselves have uniformly bounded norms after inserting the current smooth cutoffs. For $K_r$ this uses the sine difference on a smoothed leg, which costs $O(r^{-1})$ also with the rescaled second moment.

For a prescribed sequence $b_i$ of complex numbers, remove **both** local terms, absorb $z(W)K_r$ into the Gaussian, and insert
$$
                   (1+z(W))^2 b_i J_r
$$
in the remaining interaction before the change to the next scale. Integrate the shell as in Section 2 of the uniform estimate and smooth the external legs at the next scale. Denote the sequence by $W_i$, starting with the actual potential at $h_0$. If
$$
 b_i=B(W_i):=\frac{l(W_i)}{(1+z(W_i))^2}
$$
at every step, the inserted quartic equals the removed one and we have precisely the actual recursion by [GMT (6.46)–(6.51)](https://arxiv.org/pdf/1406.7710#page=53). Prescribing $b_i$ does not prescribe the kinetic coefficient. It is always computed on the incoming potential.

## 2. Contraction over a fixed number of steps

Write $D=2^d$. For fixed sufficiently large $d$ and then sufficiently large $A$, the map over $d$ steps is analytic and uniformly bounded near zero in the norm $\|\cdot\|_{r,A}$ to $\|\cdot\|_{Dr,A}$. The bound is uniform in the starting scale. To see this, first obtain the intermediate coordinates by at most $d$ individual integrations, reducing the field weight at each step by a fixed factor to cover smoothing, contractions and the second moment. One can take $A$ large enough to keep all the intermediate weights above a fixed threshold. The single-step bounds follow directly from the tree estimate (U3) with that extra weight loss and its single-group second moment estimate. The coordinates and the adjustment coefficients are thus analytic and small. Now use exactly these scalar parameters in the grouped integration of (U3), including the quartic adjustments. This has no field weight loss from the input to the final output, because the final smoothing costs only one cutoff norm and the scale factors on an uncontracted input field multiply. Its moment of order two is bounded by the same estimate in Section 3 there. The grouped integral is the composition by the plateau condition. The argument works for arbitrary inputs in a small ball of the symmetric kernel space on the current low species charts. Equivalently, allow all such position kernels and retain only evaluations at the shell and external momenta in the recursion.

We show that the derivative of this map in the input potential at zero, with zero prescribed history, has norm strictly below one. The derivative has only a single input vertex. Variations of the covariance and field rescaling acting on the zero interaction cannot contribute to the nonscalar output. Wick contractions can only decrease field degree. The subtractions preserve degree, and there is no quartic reinsertion at zero prescribed input. Thus the linear map is triangular in the degree.

The diagonal blocks preserve all legs. There are no contractions on such a block. With $p$ legs the field rescaling and norm factors give $D^{2-p/2}$, and the final smoothing in the rescaled second moment costs at most $C^p$, independent of $d$. Indeed each smoothing kernel has bounded absolute sum and bounded second moment in units of $Dr$. In estimating the diameter one may use the old diameter plus twice the maximum of the leg displacements. Its square costs at most a constant times the sum of the corresponding squares. For $p\ge6$ this gives a uniformly small bound by taking $d$ large.

For $p=4,2$ the first step removes the constant or linear coordinate, respectively. The same-degree uncontracted part then has zero coordinate throughout, because rescaling multiplies the symbol by a constant and the smooth cutoffs equal one near zero. Only the initial subtraction and final smoothing remain on this block. Relative to $D^{2-p/2}$ the gains are $C/D$ for four fields and $C/D^2$ for two. Here are the position estimates ensuring they hold with the second moment and no higher input moment.

Anchor one leg at zero, let $a$ be the maximum length of the other displacements and put $R=Dr$ just in this paragraph. With all final legs smoothed, the product of the shifted kernels has relative absolute sum with weight $1+(\operatorname{diam}/R)^2$ at most $C(1+a^2/R^2)$. This follows by summing also the common center relative to the anchored output leg, giving independent convolution sums. For $a\le R$ a derivative with respect to a continuous displacement costs $C/R$ per order up to two, by smooth Fourier inversion at scale $R^{-1}$, with the same weighted estimate uniformly along the straight shift. At degree four subtract the value with all displacements zero. The difference costs $Ca/R$ in this range. At degree two the constant part vanishes by antisymmetry, and the linear subtraction uses the centered unit difference in place of the derivative. The discrepancy of this difference from the continuous derivative is at most $C/R^3$ by the third derivative estimate. Thus the cost is $C(a^2/R^2+a/R^3)$. The displacements are integral, so this is at most $C'a^2/R^2$. These Taylor operations are made on the species sums after antisymmetrizing the Grassmann kernel and imposing the lattice symmetries, exactly the value and sine-linear multipliers of Section 1. Combinations with mismatched total node labels have zero output on these small supports. For $a>R$ use the separate bounds on the shifted product, the unshifted product and the linear subtraction. Their sum is at most $C a^2/R^2$ in either degree. Integration against the input norm with weight $1+(a/r)^2$ now gives the stated gains.

Choose $d$ so the diagonal bound is below $1/8$. With this $d$ fix an admissible starting field weight $A_0$. The derivative, independently of the choice of norm, is bounded at $A_0$ by the analytic map estimate. The part strictly decreasing degree has norm at most $C_{A_0}(A_0/A)^2$ at any $A>A_0$. Indeed for input of degree $p$ each output of degree $p'\le p-2$ picks up the relative factor $(A_0/A)^{p-p'}$, and the norm sums over degrees. Choose $A$ large so the derivative has norm below $1/4$. Uniform Cauchy estimates on the analytic maps allow a smaller fixed ball and history disk on which the input Lipschitz constant is at most $1/2$.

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
