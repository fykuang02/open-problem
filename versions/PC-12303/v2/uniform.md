# A uniform disk for the finite-size pressure difference

Here we prove the analytic estimate used to pass from fixed orders to fixed coupling. We use the **real positive coupling** conclusion (6.78) for the infinite plane from Giuliani, Mastropietro and Toninelli on the isotropic plaquette model, abbreviated GMT. We prove the complex estimates needed here in [the plane argument](plane.md). The construction is related to the finite-volume estimates in [their later paper, Appendices B and C](https://arxiv.org/pdf/1904.07526#page=69). We give the comparison argument because we need an elongated torus, both even circumference classes and no subtraction of low modes. Constants are independent of the aspect ratio.

Use the doubly antiperiodic signed torus of [flux.md](flux.md), with even lengths $M\ge L$. Define $F_{L,M}$ as the log signed partition function divided by the number of sites, **after** taking the ratio to the signed partition function at zero coupling. Use the germ equal to zero at the origin. We prove that there exist $u>0$ and a common analytic function $F_*$ such that for all sufficiently large $L$, these germs extend to $|\lambda|<u$ and
$$
      |F_{L,M}(\lambda)-F_*(\lambda)|\le C|\lambda| L^{-2}.
                                                               \tag{U1}
$$

## 1. The infinite-plane input

We specify exactly which estimates of [GMT, Height fluctuations in interacting dimers, Section 6](https://arxiv.org/pdf/1406.7710#page=46) are used. Take zero mass, zero sources and use their real-space four-species representation, with the oscillating node factors included in the kernels. Their Gaussian exponent in [(2.5)–(2.11)](https://arxiv.org/pdf/1406.7710#page=12) has the opposite sign. Set $\psi_{\rm GMT}=i\psi$ before the species decomposition. Then the exponent and every forced bond agree with [the run convention (M1)](matching.md), and the constant Jacobian cancels in normalized ratios. This phase change preserves the absolute kernel bounds and the relative kinetic coefficient. In their scale notation $h$ decreases by one, and we write $r=2^{-h}$. The low field in the potential is $\sqrt{Z_h}\psi^{(\le h)}$. Use dimensionless field
$$
             q_h=\sqrt{r Z_h}\psi^{(\le h)} .
$$
For an even potential $U$ with scalar removed and antisymmetrized coefficients $U_p$ (the monomial sum has no additional factorial), set
$$
  N_r(U)=r^2\sum_{p\ge2} A^p |U_p|_1 .
$$
Here $|\,\cdot\,|_1$ sums absolute coefficients over species and positions per unit volume, equivalently fixing the first position. All maps below act on kernels covariant under simultaneous translations in absolute value, including the species characters and the torus seam signs. This restriction is used whenever one roots a kernel at an attachment leg. Use $N_r^{[s]}$ for the same sum with an extra factor $(\operatorname{diam}(x_1,\ldots,x_p)/r)^s$. The positive integer $s$ will be chosen later. The field weight $A$ is a fixed large number.

Here are the two plane bounds we will use for sufficiently small complex $\lambda$.

* There is no mass at zero source and massless initial point. The coefficient $z_h$ of the absorbed kinetic term is analytic and $|z_h|\le C|\lambda|$ uniformly in scale. In the normalization of [GMT Claim 1, (6.37)–(6.46), Remark 13](https://arxiv.org/pdf/1406.7710#page=52), the ratios satisfy $Z_{h-1}/Z_h=1+z_h$. We never need convergence of the wave function factor to a nonzero constant.
* Write $U_h$ for the plane potential of (6.5) in the $q_h$ variables. Apply a smooth momentum cutoff $P_h$ to each external field, equal to one on the support of the low cutoff $\chi_h$ and supported in a ball of radius $C/r$ inside each species chart. Write $W_h=U_h(P_h q_h)$ for this representative. For any sufficiently large fixed $A$, shrinking the coupling disk if necessary,
$$
                         N_r(W_h)\le C_A|\lambda|.              \tag{U2}
$$
At all sufficiently low scales take a dilation of a fixed smooth cutoff whose plateau also contains the support of $P_{h-1}$. This is possible by taking its outer to inner radius ratio strictly between one and two and the inner radius large enough in rescaled coordinates. Choose it invariant under the coordinate symmetries.

[The proof of these two bounds](plane.md) uses the unweighted group estimate and its fixed-moment version from Sections 2 and 3 below, as well as the fixed number of initial steps described in Section 5. For that use the kinetic coefficients and local quartic adjustments are temporarily treated as small prescribed parameters. The group estimates themselves are single-group statements. In particular their proof uses only the indicated small inputs and no bound on an infinite trajectory. We use neither a complex interpretation of the real exponents in GMT (6.66) nor an inference from the radius of analyticity alone to boundedness on a common disk.

The representative is chosen before restricting external variables to the actual low support. In applying the recursion at sufficiently low scales we need it only at momenta of size $C/r$. The node characters are those of GMT (2.22). A combination of two or four labels with nonzero total node shift cannot conserve momentum on this enlarged support, since a nonzero mismatch is at least $\pi$. The local quadratic in GMT (6.17) therefore reduces to the diagonal species terms of (6.19), and the local quartic has only the four distinct species. The subtractions and additions are exact on the enlarged support, with the localized quartic put back in the exponential. The only term moved to the Gaussian in the actual recursion is the localized kinetic term. The next smoothed potential is thus obtained by the ordinary shell integral with this term removed and with the next cutoff on its external variables. The preceding cutoff can be omitted since it is one on both the shell and the next external support. For the finitely many initial steps one can simply define the extension by the explicit algebraic prescription of subtracting the diagonal sine term and integrating the shell with external variables left free, with no external smoothing until the starting deep scale. This agrees with the physical recursion on its supports. Indeed at the first step the input has no quadratic term, and at the other initial steps the quadratic identity holds on the actual supports by GMT Claim 1. The covariance of the next shell and that of the remaining low field are supported within the current low support. Thus no off-support value can change the physical orbit or the coordinates extracted at zero, where the cutoffs have a plateau.

## 2. A block of shells

We give details to derive spatial moment bounds and to handle finite-volume errors without running a new finite-volume beta function. At each step, **also on the torus**, absorb exactly the plane quadratic term. Its coefficient being prescribed makes this an algebraic change of measure for any potential if the same term is subtracted from that potential. In the $q_h$ coordinates the substitution in the remaining potential is
$$
 q_h=\xi_h+\alpha_h q_{h-1},\qquad
 \alpha_h=\sqrt{Z_h/(2 Z_{h-1})},\qquad |\alpha_h|\le a_0<1 .
$$
By [GMT (6.43)–(6.45)](https://arxiv.org/pdf/1406.7710#page=53) the covariance of $\xi_h$ is the massless sine propagator on the shell multiplied by $r(\chi_h-\chi_{h-1})/(1+z_h\chi_h)$, with the constant species matrices of (6.4). In particular its position kernel is bounded by $C_N(1+|x|/r)^{-N}$ for every $N$ and has a Gram representation with vectors of norm bounded by a constant. These follow by rescaling and integration by parts, and by splitting the Fourier multiplier into square roots of its absolute value and phase. The same bounds on the absolute sum divided by $r^2$ and on Gram vectors hold for the sampled torus while $r\le C L$. Use the image sum with signs for the former and count the grid points in the support for the latter. Everything here is analytic on a smaller disk, with Gram factorizations used only for estimates.

Group $d$ steps, where $d$ is fixed so large that
$$
       a_0^d\sup_h\|P_h\|_{\ell^1\to\ell^1}<1/2,
       \qquad D=2^d .
$$
Use an external cutoff only at the end of the group. The consecutive integrals are a single Gaussian expectation over the independent shells. Indeed, at the start substitute
$$
 q_h=\xi_h+\alpha_h\xi_{h-1}+\cdots+
          (\alpha_h\cdots\alpha_{h-d+1})P_{h-d}q_{h-d}.
$$
Include each subtracted quadratic at its own step as an additional vertex depending on the corresponding suffix of this sum, with the coefficients starting at that step. This equality follows by exponentiating the intervening logarithms and integrating successively. It includes all scalar increments from the interaction, excluding only the separate Gaussian normalizers. Each quadratic may be smoothed at its own scale because of the supports. Its input norm and any fixed spatial moment norm, in units of $r$, are $O_{d,s,A}(|\lambda|)$. Indeed, after including the norm factor $r_i^2$, its multiplier is a constant times $r_i z_i \sin k_\ell$ in the variables at radius $r_i$, with smooth cutoffs at momentum $O(1/r_i)$. All radii in the group are comparable up to $D$. These auxiliary vertices have degree two and can therefore absorb any bounded loss in the external field factor.

Let $T_r(U)$ be the nonscalar output and $b_r(U)$ the scalar per site of this group. These symbols include the prescribed kinetic subtractions and omit the Gaussian normalizers. We have, in either geometry, for $N_r(U),N_r(U')$ sufficiently small,
$$
 \begin{aligned}
 N_{Dr}(T_r(U))+r^2|b_r(U)|&\le K(N_r(U)+|\lambda|),\\
 N_{Dr}(T_r(U)-T_r(U'))+r^2|b_r(U)-b_r(U')|
                                      &\le K N_r(U-U').
 \end{aligned}                                                  \tag{U3}
$$
The constants can be fixed independently of all subsequent choices of spatial moment order. We explain the absolute majorant.

Apply [GMT Lemma 3, formula (6.59)](https://arxiv.org/pdf/1406.7710#page=59) to the cumulant on $v$ vertices. Choose a tree of propagators joining them. Every other contracted leg costs a constant $C_d$ by the Gram inequality on the interpolated Pfaffian, since the interpolation factors are scalar products of unit vectors. A tree edge costs $C_d r^2$ in the relative position sum. Each input kernel costs its norm divided by $r^2$, leaving $r^{-2}$ overall. The normalization of the nonscalar output adds only $D^2$ after this cancellation. For a vertex of degree $p$ incident to $l$ tree edges, choose the tree legs and sum the other field choices. After dividing by $A^p$ the cost is bounded by
$$
 (p)_l(C_d/A)^l (1/2+C_d/A)^{p-l}\le C^{l+1}l!,
$$
where $(p)_l=p!/(p-l)!$. Choose $A$ large after $d$. The strict slack also absorbs a fixed power of $p$. Finite species or shell sums on contracted fields are included in $C_d$. For auxiliary quadratic vertices use a fixed extra constant. If one also adds a prescribed local quartic correction at a step, smooth it at that step for the same support reason. It has bounded degree and norm at its own radius bounded by a constant times its dimensionless coefficient. Its coefficient is included among the small input sizes in (U3), and the proof is identical. Summing $\prod l_i!$ over labeled trees costs at most $v!C^v$ by the Prüfer formula, since for fixed degrees the count is $(v-2)!/\prod (l_i-1)!$. The single vertex case uses the Gaussian moment directly. Division by $v!$ gives a geometric majorant and distinguishing a changed input proves the second bound. Antisymmetrization does not increase absolute sums.

## 3. Spatial moments of the plane representatives

For every sufficiently large **fixed** integer $s$ we may further shrink the disk so that
$$
                        N_r^{[s]}(W_h)\le C_s|\lambda|          \tag{U4}
$$
through all grouped scales. Here is a proof using (U2) and the same absolute sums. In a tree term bound the output diameter by the sum of the input diameters, tree edge lengths and twice the maximum displacement from the final smoothing. Write this bound as $X+Y$ where $X$ is the sum of the $v$ input diameters. Use
$$
 (X+Y)^s\le 2 X^s+C_sY^s,\qquad
 X^s\le v^{s-1}\sum_i\operatorname{diam}_i^s .
$$
All $Y$ moments in units of $Dr$ are summable by the smooth shell and final kernels. A maximum over external legs costs at most one sum over those legs. The resulting polynomial factors in degrees and number of vertices are absorbed by the slack in (U3) and the geometric series. Auxiliary vertex moments are already bounded. In particular, for a single group and a fixed moment such as $s=2$, the same tree majorant, allowing each input its moment plus its unweighted norm, proves uniform boundedness and analyticity of the map on a small ball in the sum norm. The factor polynomial in $v$ is harmless and one can use the unweighted estimate on all but the one marked input. No moment contraction is asserted in that single-group bound. For the term with only one input vertex and no auxiliary vertex, the coefficient on its input moment is at most $2 K_0 D^{-s}$ with $K_0$ independent of $s$, by the unweighted majorant. In terms with at least two vertices the coefficient is bounded by $C_s|\lambda|$ since one other small vertex remains by (U2). Hence
$$
 N_{Dr}^{[s]}(W_{h-d})\le
  (2 K_0 D^{-s}+C_s|\lambda|)\,N_r^{[s]}(W_h)+C_s|\lambda|.
$$
Take $s$ large and the disk small to make the multiplier less than $1/2$. The representatives in this recurrence are precisely those of Section 1 by the plateau support property. The initial moment estimate follows from the exponentially summable runs in (M1) and finitely many smooth integrations, detailed below. This proves (U4).

## 4. Periodization of one group

For an even plane kernel let $\Pi$ denote signed periodization. Fix one leg in a fundamental cell, sum all lifts of the other positions with the antiperiodic signs for their displacements by periods, and extend covariantly. Equivalently sample its reduced Fourier kernel at the torus momenta. The rule is independent of the distinguished leg, as moving all legs by a period gives sign one. All node factors have period dividing two. We have $N_r(\Pi U)\le N_r(U)$. For a scalar density $\Pi$ is the identity. Subscripts $T,\infty$ on the maps distinguish finite and infinite geometry.

As long as $r\le C L$, with any fixed $C$, the absolute majorant gives
$$
 \begin{aligned}
 &N_{Dr}\big(T_{r,T}(\Pi W_h)-\Pi T_{r,\infty}(W_h)\big)\\
 &\qquad + r^2|b_{r,T}(\Pi W_h)-b_{r,\infty}(W_h)|
                         \le C_s|\lambda|(r/L)^s .              \tag{U5}
 \end{aligned}
$$
Here and below group membership includes every prescribed kinetic subtraction. Their smoothed kernels are also periodizations.

For clarity, in each tree summand lift one vertex and then recursively lift a child along its tree line. A vertex includes the lifts in its input kernel, so after choosing the lift of the entering leg all other legs have their own plane positions. Each signed tree line unfolds by the image sum of the corresponding shell. Summing an attachment point in a cell and its image index is exactly summing its lifted position in the plane. External convolution lines unfold the same way with their terminal positions reduced to the torus. Changes of a leg's lift insert a sign on its field. These signs cancel in pairs for a contracted leg with the corresponding transformation of its covariance, leaving just the periodization signs on the external variables. Equivalently, changing all lifts at a vertex costs no sign by even degree. One global position remains per unit volume. This also works for a scalar diagram by fixing any one root position. The two expressions thus have identical tree factors and input sums. In the remaining Pfaffian the torus entries are signed periodized covariances evaluated at the **lifted** positions and the plane entries are the ordinary covariances.

If the sum of input diameters and tree lengths exceeds $L/4$, keep the moment of order $s$ of that sum and pay $(4/L)^s$. Section 3 and (U4) give the claimed bound with no restriction on the number of external legs. Otherwise every pair of lifted residual positions is within $L/4$. The image correction in any one covariance is $O_s((r/L)^s)$ since the periods are at least $L$ and the smooth kernels admit arbitrary polynomial decay. Interpolate linearly between the two Pfaffian matrices. The derivative is a sum of single entry differences times Pfaffian minors up to signs. The interpolant has uniformly bounded Gram vectors by the direct sum construction with square roots of the interpolation coefficients, including the tree interpolation vectors. Apply the same Gram bound to its minors. The quadratic cost in the number of legs is absorbed in the strict field slack and the geometric sum of Section 2. This proves (U5). No decay assertion on a finite-volume remainder is required.

## 5. Initial scales and Gaussian normalizations

The bare potential on the plane is the convergent version of the run expansion (M1) in [matching.md](matching.md). On either cycle a nonwrapping run of $m$ marked plaquettes with $m+1$ forced edges has coefficient $(e^\lambda-1)^m$. This includes a path using every edge in that stack with one unmarked link. A full cycle of $m$ marks has only $m$ forced edges and is included once per cycle. At a seam each forced edge has its signed Kasteleyn weight. Expanding the exponential gives the exact signed matching sum, since distinct connected components have disjoint vertices. The periodized plane series agrees except for terms of length at least $L-1$. Repetition of a Grassmann generator forces zero. At length $m$ the sum per site with any fixed field weight, any fixed polynomial diameter moment and the species decomposition is bounded by $C^m |e^\lambda-1|^m$ with an adjusted constant. Thus in the initial norm the discrepancy is bounded by $C_s|\lambda|L^{-s}$ for every fixed $s$, decreasing the disk if needed.

One can start the grouped steps at any sufficiently negative fixed $h_0$. Use the four smooth shifted charts forming a partition of unity and the species change of [GMT (2.20)–(2.22)](https://arxiv.org/pdf/1406.7710#page=15). The finitely many high shells down to $h_0$ are smooth and have the same bounds in units of lattice spacing with possibly large fixed constants. All the shifts preserve the finite antiperiodic grid. The initial integrations through $h_0$ use only finitely many such matrices and the prescribed plane kinetic subtractions. The same tree estimate applies with a **larger input field weight** at the microscopic level to absorb their fixed external leg norms and the final smoothing. The bare geometric bound just given holds for every such fixed weight on a sufficiently small disk. The moment argument for finitely many steps needs no contraction. Unfolding their trees therefore gives (U5) with $r=1$ up to fixed constants and an initial nonscalar error $O_s(|\lambda|L^{-s})$. These integrations may be made before projecting to the small external support at $h_0$. At intermediate steps no external modes outside the actual shell and final support are then needed. Constant phases and the change of Gaussian coordinates cancel in normalization at zero coupling.

The scalar from absorbing each quadratic term must be counted separately. By (6.38) at zero mass the Gaussian normalizer contributes the trace per site of $\tfrac12\log(1+z_h\chi_h)$ over the species momenta in the Majorana convention. This follows as well by taking the Pfaffian ratio, whose square is the determinant ratio. The logarithm is its analytic branch at zero. The use of the full sine kinetic symbol is important here. The integrand is a smooth bump with rescaled derivatives bounded by $C_s|\lambda|$. By Fourier summation its torus density differs from the plane density by
$$
                C_s|\lambda|r^{-2}(r/L)^s
$$
in absolute value through $r\le C L$. Each plane density by itself is bounded by $C|\lambda|r^{-2}$. There is no omission of special modes or compensating logarithm in this computation.

## 6. Iteration

Use the grouped map on the torus with input $W_h^T$, starting from Section 5. Let $e_r=N_r(W_h^T-\Pi W_h)$. By (U3) and (U5),
$$
                  e_{Dr}\le K e_r+C_s|\lambda|(r/L)^s .         \tag{U6}
$$
Choose $s>2$ large enough for (U4) and $D^s>2K$, in that order of constants. Iteration gives $e_r\le C_s'|\lambda|(r/L)^s$ through the first grouped scale whose low support contains no antiperiodic mode. Such a scale can be chosen with $cL\le r\le C L$ because the distance from a horizontal node is at least $\pi/L$ and the chart radius is a fixed multiple of $1/r$. A harmless number of empty shells may be included. Take the coupling disk small enough that the bound and (U2) keep every input inside the small ball for (U3). This closes the induction uniformly for $M\ge L$. The terminal interaction evaluated with zero remaining covariance makes no further scalar contribution.

Let $F_*$ be the sum of the plane scalar increments, including the Gaussian terms. It is analytic by absolute locally uniform convergence since each group costs $O(|\lambda|r^{-2})$. The plane tail from the stopping radius is $O(|\lambda|L^{-2})$. By (U3), (U5), (U6) and the Gaussian estimate, the preceding scalar differences sum to at most
$$
             C_s|\lambda|\sum_{r\le C L} r^{-2}(r/L)^s
                                      \le C_s'|\lambda|L^{-2}
$$
over the geometric scales, including the initial error. All the logarithms obtained from truncated expectations agree with their finite-volume germs by Taylor expansion. Their analytic continuations on the common disk exponentiate to the required signed ratio by the identity theorem. This proves (U1). In particular the bound concerns the physical lattice model's **signed** generating function. The identification of the resulting infinite-length pressure with the positive free-end pressure is a separate step in [flux.md](flux.md).
