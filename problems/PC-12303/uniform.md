# A uniform disk for the finite-size pressure difference

Here we prove the analytic estimate used to pass from fixed orders to fixed coupling. We use the **real positive coupling** conclusion (6.78) for the infinite plane from Giuliani, Mastropietro and Toninelli on the isotropic plaquette model, abbreviated GMT. We prove the complex estimates needed here in [the plane argument](plane.md). The construction is related to the finite-volume estimates in [their later paper, Appendices B and C](https://arxiv.org/pdf/1904.07526#page=69). We give the comparison argument because we need an elongated torus, both even circumference classes and no subtraction of low modes. Constants are independent of the aspect ratio.

Use the doubly antiperiodic signed torus of [flux.md](flux.md), with even lengths $M\ge L$. Define $F_{L,M}$ as the log signed partition function divided by the number of sites, **after** taking the ratio to the signed partition function at zero coupling. Use the germ equal to zero at the origin. We prove that there exist $u>0$ and a common analytic function $F_*$ such that for all sufficiently large $L$, these germs extend to $|\lambda|<u$ and
$$
      |F_{L,M}(\lambda)-F_*(\lambda)|\le C|\lambda| L^{-2}.
                                                               \tag{U1}
$$

## 1. The infinite-plane input

We specify exactly which estimates of [GMT, Height fluctuations in interacting dimers, Section 6](https://arxiv.org/pdf/1406.7710v4#page=46) are used. Take zero mass, zero sources and use their real-space four-species representation, with the oscillating node factors included in the kernels. Their Gaussian exponent in [(2.5)–(2.11)](https://arxiv.org/pdf/1406.7710v4#page=12) has the opposite sign. Set $\psi_{\rm GMT}=i\psi$ before the species decomposition. Then the exponent and every forced bond agree with [the run convention (M1)](matching.md), and the constant Jacobian cancels in normalized ratios. This phase change preserves the absolute kernel bounds and the relative kinetic coefficient. In their scale notation $h$ decreases by one, and we write $r=2^{-h}$. The low field in the potential is $\sqrt{Z_h}\psi^{(\le h)}$. Use dimensionless field
$$
             q_h=\sqrt{r Z_h}\psi^{(\le h)} .
$$
For an even potential $U$ with scalar removed and antisymmetrized coefficients $U_p$ (the monomial sum has no additional factorial), set
$$
  N_r(U)=r^2\sum_{p\ge2} A^p |U_p|_1 .
$$
Here $|\,\cdot\,|_1$ sums absolute coefficients over species and positions per unit volume, equivalently fixing the first position. All maps below act on kernels covariant under simultaneous translations in absolute value, including the species characters and the torus seam signs. This restriction is used whenever one roots a kernel at an attachment leg. Use $N_r^{[s]}$ for the same sum with an extra factor $(\operatorname{diam}(x_1,\ldots,x_p)/r)^s$. The positive integer $s$ will be chosen later. The field weight $A$ is a fixed large number.

**The two cutoffs.** Take $\varepsilon=\pi/16$. In [GMT Appendix C, (C.2)–(C.3)](https://arxiv.org/pdf/1406.7710v4#page=86) let $F_\varepsilon$ be the cumulative integral normalized to total mass one of
$$
 {\bf1}_{|t|<\varepsilon}\exp\big[-1/(1-t^2/\varepsilon^2)\big],
 \qquad
 \theta_\varepsilon(t)=F_\varepsilon(t+\pi/2)F_\varepsilon(\pi/2-t).
$$
The even Gevrey-2 function $\theta_\varepsilon$ is one on $|t|\le a=7\pi/16$ and zero on $|t|\ge b=9\pi/16$. Work on the principal square with $2\pi$ periodic extension. The four nodes $p_\gamma$ in GMT order are $\pi(00,10,11,01)$, where each pair of digits denotes a vector. Use
$$
 \chi_0(k)=\bar\chi(k)=\theta_\varepsilon(k_1)\theta_\varepsilon(k_2),
 \qquad
 \chi_h(k)=\theta_\varepsilon(2^{-h}|k|)\quad(h<0),
 \qquad f_h=\chi_h-\chi_{h-1}.
$$
Here the radial dilation in [GMT (2.35)–(2.36)](https://arxiv.org/pdf/1406.7710v4#page=18) is of the central bump in (C.3), extended periodically **after** dilation. Equivalently sum $\theta_\varepsilon(2^{-h}|k+2\pi n|)$ over $n\in\mathbb Z^2$. Dilating an already periodic function on the covering space would create extra peaks and violate the shell support required in GMT. The radial cutoff here is independent of the current filter in matching.md.

For the periodization $\widetilde\theta$ of $\theta_\varepsilon$ one has $\widetilde\theta(t)+\widetilde\theta(t-\pi)=1$. In the transition region this is $F_\varepsilon(u)+F_\varepsilon(-u)=1$, and elsewhere the two values are zero and one in some order. Taking the product proves $\sum_\gamma\bar\chi(k-p_\gamma)=1$. Each chart excludes the other three nodes since $b<\pi$. For $h<0$, $\chi_h$ equals one up to radius $a/r$ and vanishes from radius $b/r$ on. The inequality $b/2=9\pi/32<a$ also puts the entire first radial support inside the top square plateau. Hence for every $h\le0$
$$
 \chi_h\chi_{h-1}=\chi_{h-1},\qquad
 \operatorname{supp} f_h\subset
 \{a/(2r)\le |k|\le b/r\}\quad(h<0).
$$
The top shell has the same inner radius at $r=1$ and lies in the square $|k|_\infty\le b$. These bounds also imply separation of shells whose indices differ by at least two.

**External representatives.** Set $h_0=-3$. For $h\le h_0$ take
$$
 P_h(k)=p_*(rk),\qquad
 p_*(u)=F_{\pi/16}\big(11\pi/16-|u|\big),
$$
again using the principal square before periodic extension. The plateau reaches $5\pi/8$ and the support ends at $3\pi/4$ in rescaled momentum. Thus $P_h=1$ on $\operatorname{supp}\chi_h$ since $b<5\pi/8$. On $\operatorname{supp}P_{h-1}$ we have $r|k|\le 3\pi/8<a$, so both $\chi_h$ and $P_h$ equal one there. These inclusions persist for all deeper external supports. The radial multiplier is smooth at zero because it is constant there. Its inverse transform on the lattice is the restriction of $r^{-2}\check p_*(x/r)$, so its absolute sum with any fixed rescaled polynomial weight is bounded uniformly.

In the enlarged support, for $n=2,4$ the sum of the lengths of $n$ slow momenta is at most $3n\pi/(4r)\le3\pi/8<\pi$. A nonzero sum of node labels modulo $2\pi$ has distance at least $\pi$ from zero. Thus momentum conservation forces zero total node shift and zero total slow momentum. At $h=-1,-2$ we need the corresponding exclusion only for quadratic terms on the actual support, where $2b/r\le 9\pi/16<\pi$. The bare interaction has no quadratic term. For the earlier quartic localizations in (6.11) any repeated species vanishes at the common site and the four distinct species have zero total node shift. All nonlocal quartic terms are kept in the integration, including any sectors with nonzero node shift allowed at high scales.

Use the plane potential of (6.5) in $q_h$ coordinates, with the scalar removed, and denote it by $U_h$. Define $W_h(q)=U_h(P_h q)$ for $h\le h_0$. On the initial scales use the unsmoothed extension of §5. At subsequent steps one may also leave external variables free in the shell calculation before applying the next $P_{h-1}$. Indeed every input leg is evaluated either on $\operatorname{supp} f_h$ or on $\operatorname{supp}P_{h-1}$, where the current $P_h$ acts identically. Already on the actual low support the Taylor coordinates are determined near zero in the sectors of zero node shift. Thus this choice of extension and smoothing leaves the physical recursion and all extracted coordinates unchanged. The trial maps in [plane.md](plane.md) can act on arbitrary symmetric position kernels in the indicated norm.

**Plane estimates.** For sufficiently small complex $\lambda$ the mass stays zero, $Z_0=1$, $Z_{h-1}/Z_h=1+z_h$, and the kinetic coefficients $z_h$ are analytic with $|z_h|\le C|\lambda|$ uniformly. For any sufficiently large fixed $A$ on a possibly smaller disk one has
$$
 N_r(W_h)\le C_A|\lambda|. \tag{U2}
$$
[The plane proof](plane.md) derives these estimates using the single group bounds in §§2–3 and the initial estimates in §5. For those bounds one may prescribe small independent kinetic coefficients and quartic adjustments. No infinite trajectory estimate enters a single group. GMT (6.77)–(6.78) is used on the real plane orbit as specified in plane.md §1.

## 2. A block of shells

**One exact step.** Use the plane kinetic coefficient $z=z_h$ also on the torus, by adding and subtracting $zK_r$ for any incoming interaction. For the local terms and Fourier convention of [plane.md §1](plane.md) put
$$
 H(k)=\operatorname{diag}_{\gamma=1}^4(-i\sin k_1+(-1)^{\gamma+1}\sin k_2),
 \qquad G_0(k)=\tfrac12 H(k)^{-1}.
$$
This is the massless matrix in [GMT (6.3)–(6.4)](https://arxiv.org/pdf/1406.7710v4#page=46). In $q_h$ variables the incoming covariance is $M_h=r\chi_h G_0$. The kernel in the exponent $\tfrac12 q_h V q_h=z K_r(q_h)$ is $V=-2z H/r$. Hence the change of Gaussian in [GMT (6.36)–(6.41)](https://arxiv.org/pdf/1406.7710v4#page=52) gives
$$
 I-M_hV=(1+z\chi_h)I,\qquad
 M'_h=\frac{r\chi_h}{1+z\chi_h}G_0,\qquad
 \widetilde Z_{h-1}(k)=Z_h(1+z\chi_h(k)),\quad
 Z_{h-1}=Z_h(1+z).
$$
The scalar is given separately in §5. On the plane these multiplier equalities hold almost everywhere, with the massless $1/|k|$ singularity locally integrable. The mass update (6.39) is identically zero. We restrict to $|z|<1/4$ for this step.

Using $\chi_h\chi_{h-1}=\chi_{h-1}$ in [GMT (6.42)–(6.45)](https://arxiv.org/pdf/1406.7710v4#page=53) gives
$$
 \widetilde f_h
 =\frac{(1+z)\chi_h}{1+z\chi_h}-\chi_{h-1}
 =\frac{(1+z) f_h}{1+z\chi_h}.
$$
The covariance of $\psi^{(h)}$ is $\widetilde f_h G_0/Z_{h-1}$. Consequently the field $\xi_h=\sqrt{rZ_h}\,\psi^{(h)}$ entering the original interaction has covariance
$$
 C_h=r\frac{Z_h}{Z_{h-1}}\widetilde f_h G_0
 =\frac{r}{1+z}\frac{(1+z) f_h}{1+z\chi_h}G_0
 =\frac{r f_h}{1+z\chi_h}G_0.
$$
This is the cancellation between (6.40) and (6.45). Indeed
$$
 M'_h=C_h+\alpha_h^2(2r\chi_{h-1}G_0),\qquad
 q_h=\xi_h+\alpha_h q_{h-1},\qquad
 \alpha_h=\frac{1}{\sqrt{2}}\exp[-\tfrac12\operatorname{Log}(1+z)].
$$
Here $\operatorname{Log}$ is zero at 1, $|\alpha_h|\le a_0=\sqrt{2/3}<1$, and the two fields on the right are independent. Choose successive square roots of $Z_h$ by these ratios starting at $Z_0=1$.

Write $\mathscr R_h=U_h-zK_r-l_hJ_r$ for the actual plane remainder, $l_h=l(U_h)$. In the variable $s=\sqrt{Z_{h-1}}\psi^{(\le h)}$ of (6.46), the old $q_h$ is $\sqrt{r/(1+z)}\,s$ with the indicated branch. Therefore the exponent after absorption is
$$
 \mathscr R_h\big(\sqrt{r/(1+z)}\,s\big)
 + \frac{l_h}{(1+z)^2}\sum_x s_{x,1}s_{x,2}s_{x,3}s_{x,4}.
$$
This gives (6.46)–(6.49) with zero sources, $\lambda_h=l_h/(1+z)^2$, and the value (6.50) checked in §5. Reverting to dimensionless fields, (6.51) is exactly
$$
 \widetilde E^{(h-1)}+U_{h-1}(q)
 =\log\mathbb E_{C_h}\exp\big[(U_h-zK_r)(\xi_h+\alpha_h q)\big].
$$
The left scalar is the value at $q=0$, understood per unit volume for vacuum terms on the plane. The Gaussian normalization has already been separated. For a torus input simply substitute that input in this last identity while keeping the plane $z$ and covariance. These are finite Wick identities or identities of connected coefficients before summation, and the estimates below justify convergence. The external smoothing of §1 can be applied to the output.

**Bounds for the shells.** For $h<0$, $k=u/r$ ranges on the fixed annulus $a/2\le|u|\le b$ for the shell. There $r\sin(u_j/r)$ and its derivatives of each fixed order are bounded and the modulus of each $rH_{\gamma\gamma}(u/r)$ is bounded below. The multiplier $r^{-2} C_h(u/r)$ therefore has bounded derivatives of every fixed order, uniformly for $|z|\le1/4$. At $h=0$ the support avoids all four zeros. Fourier inversion gives $|C_h(x)|\le C_N(1+|x|/r)^{-N}$ for every $N$, and the absolute integral of each multiplier is bounded. Factoring the absolute value into square roots and placing the phase on one vector gives bounded Gram norms. On an even doubly antiperiodic torus the signed image sum bounds the absolute kernel sum by $Cr^2$. For $r\le C L$ there are at most $C'(1+L/r)(1+M/r)\le C''LM/r^2$ grid points in the support per species, giving the same Gram bound. The covariances are analytic in $z$, and the absolute-value factorization is used only for estimates.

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

Apply [GMT Lemma 3, formula (6.59)](https://arxiv.org/pdf/1406.7710v4#page=59) to the cumulant on $v$ vertices. Choose a tree of propagators joining them. Every other contracted leg costs a constant $C_d$ by the Gram inequality on the interpolated Pfaffian, since the interpolation factors are scalar products of unit vectors. A tree edge costs $C_d r^2$ in the relative position sum. Each input kernel costs its norm divided by $r^2$, leaving $r^{-2}$ overall. The normalization of the nonscalar output adds only $D^2$ after this cancellation. For a vertex of degree $p$ incident to $l$ tree edges, choose the tree legs and sum the other field choices. After dividing by $A^p$ the cost is bounded by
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
                         \le C_s|\lambda|(r/L)^s .
 \end{aligned}
 \tag{U5}
$$
Here and below group membership includes every prescribed kinetic subtraction. Their smoothed kernels are also periodizations.

For clarity, in each tree summand lift one vertex and then recursively lift a child along its tree line. A vertex includes the lifts in its input kernel, so after choosing the lift of the entering leg all other legs have their own plane positions. Each signed tree line unfolds by the image sum of the corresponding shell. Summing an attachment point in a cell and its image index is exactly summing its lifted position in the plane. External convolution lines unfold the same way with their terminal positions reduced to the torus. Changes of a leg's lift insert a sign on its field. These signs cancel in pairs for a contracted leg with the corresponding transformation of its covariance, leaving just the periodization signs on the external variables. Equivalently, changing all lifts at a vertex costs no sign by even degree. One global position remains per unit volume. This also works for a scalar diagram by fixing any one root position. The two expressions thus have identical tree factors and input sums. In the remaining Pfaffian the torus entries are signed periodized covariances evaluated at the **lifted** positions and the plane entries are the ordinary covariances.

If the sum of input diameters and tree lengths exceeds $L/4$, keep the moment of order $s$ of that sum and pay $(4/L)^s$. Section 3 and (U4) give the claimed bound with no restriction on the number of external legs. Otherwise every pair of lifted residual positions is within $L/4$. The image correction in any one covariance is $O_s((r/L)^s)$ since the periods are at least $L$ and the smooth kernels admit arbitrary polynomial decay. Interpolate linearly between the two Pfaffian matrices. The derivative is a sum of single entry differences times Pfaffian minors up to signs. The interpolant has uniformly bounded Gram vectors by the direct sum construction with square roots of the interpolation coefficients, including the tree interpolation vectors. Apply the same Gram bound to its minors. The quadratic cost in the number of legs is absorbed in the strict field slack and the geometric sum of Section 2. This proves (U5). No decay assertion on a finite-volume remainder is required.

## 5. Initial scales and Gaussian normalizations

The bare potential on the plane is the convergent version of the run expansion (M1) in [matching.md](matching.md). On either cycle a nonwrapping run of $m$ marked plaquettes with $m+1$ forced edges has coefficient $(e^\lambda-1)^m$. This includes a path using every edge in that stack with one unmarked link. A full cycle of $m$ marks has only $m$ forced edges and is included once per cycle. At a seam each forced edge has its signed Kasteleyn weight. Expanding the exponential gives the exact signed matching sum, since distinct connected components have disjoint vertices. The periodized plane series agrees except for terms of length at least $L-1$. Repetition of a Grassmann generator forces zero. At length $m$ the sum per site with any fixed field weight, any fixed polynomial diameter moment and the species decomposition is bounded by $C^m |e^\lambda-1|^m$ with an adjusted constant. Thus in the initial norm the discrepancy is bounded by $C_s|\lambda|L^{-s}$ for every fixed $s$, decreasing the disk if needed.

**Microscopic conventions and the first three shells.** For a plane run of $j$ edges, [GMT (2.44)](https://arxiv.org/pdf/1406.7710v4#page=18) includes the sign $(-1)^j$ with the coefficient $(e^\lambda-1)^{j-1}$. Under $\psi_{\rm GMT}=i\psi$ the $j$ bond products contribute another $(-1)^j$, giving (M1). The same change of phase converts the quadratic exponent. The constant Jacobian cancels from the normalized expectation.

Let $\varphi_a$ be the independent unphased summands of the field of matching.md after removing $e^{i\pi a\cdot x}$. Split its covariance by the four translates of $\bar\chi$ of §1. This is the Gaussian addition formula, valid even where the charts overlap. Each summand carries one cutoff in its covariance. With the inverse transform $e^{-ik\cdot x}$ used here, the old momentum is $\pi a-k$. In [GMT (2.20)–(2.24)](https://arxiv.org/pdf/1406.7710v4#page=15) the reconstruction phases are $(1,-i,i,1)$, so the species of $i\psi$ are
$$
 (i\varphi_{00},-\varphi_{10},\varphi_{11},i\varphi_{01}).
$$
Indeed $K(\pi a-k)=2(-1)^{a_1}H_{\gamma\gamma}(k)$ for $p_\gamma=\pi a$, and the square of the corresponding species phase in this tuple is $-(-1)^{a_1}$. Multiplying the old covariance $-\bar\chi(k)/K(\pi a-k)$ by this square gives $\bar\chi(k)(G_0)_{\gamma\gamma}(k)$. The ordered product is $\varphi_{00}\varphi_{11}\varphi_{01}\varphi_{10}$. The changes of momentum preserve the antiperiodic grids because both side lengths are even.

Only a single marked plaquette can contribute to the bare quartic. Its horizontal and vertical pairs both give the order $(x,x+e_1,x+e_2,x+e_1+e_2)$ with positive sign, the latter by $i^2$ and one transposition. Thus the coefficient is $2(e^\lambda-1)$ as in [GMT (2.52)](https://arxiv.org/pdf/1406.7710v4#page=20). In localizing, take the determinant of the reconstruction matrix with rows in this site order and columns in GMT order. The common-site characters have product one, as do the reconstruction phases. The remaining determinant is
$$
 \det\begin{pmatrix}
 1&1&1&1\\
 1&-1&-1&1\\
 1&1&-1&-1\\
 1&-1&1&-1
 \end{pmatrix}=-16.
$$
Hence $l_0=-32(e^\lambda-1)$. All runs have degree at least four, so $z_0=0$ and $Z_0=Z_{-1}=1$. This gives exactly $\lambda_0=l_0$ in GMT (6.50).

Use §2 first with $r=1$, $f_0=\bar\chi-\chi_{-1}$, $C_0=f_0G_0$ and $\alpha_0=2^{-1/2}$. Integrate the full bare interaction and remove the scalar at zero external field. The remaining field has covariance $2\chi_{-1}G_0$ in $q_{-1}$. At $h=-1$ and then $-2$, read the actual plane $z_h$ from the diagonal sine part of the incoming plane potential. Subtract that term in both geometries and use §2 with $r=2,4$ respectively. On the plane the quartic localization plus its remainder restores the whole quartic, precisely as in (6.41) and (6.46)–(6.51). At each of these steps define the extension by the indicated diagonal sine subtraction and shell expectation with external variables left free. At $h=-2$ put $P_{-3}$ on the outgoing external legs. The final support lies inside the plateau of $\chi_{-2}$, and each intermediate shell and all later external arguments lie in the preceding low support. The support and localization checks of §1 thus give equality with the physical plane recursion on its supports, including a neighborhood of zero for every Taylor coordinate used. On the torus this is the exact change of measure of §2, with any difference from the prescribed plane quadratic retained in the interaction.

All three shells have smooth multipliers on fixed compact supports away from the free singularities. For each fixed target weight and moment, the tree bound of §2 applies successively by choosing the preceding weight large enough to make the cost of an external leg, including any smoothing, at most half that weight. The geometric bare estimate is valid at the resulting fixed initial weight. The moment argument of §3 applies a finite number of times without any contraction condition. The position moment controls each new kinetic coordinate by [plane.md §1](plane.md), so by decreasing the disk these three steps are analytic and $O(|\lambda|)$ for the nonscalar outputs and scalar increments. For the periodized comparison use §4 at each step with the same kinetic coefficient in both geometries. The finite weight losses above also allow one distinguished input in the tree bound. Thus the initial discrepancy and the three unfolding errors give $O_s(|\lambda|L^{-s})$ in the output norm and in the interaction scalar density. This proves the initial estimate needed in §6.

**Gaussian scalar and its branch.** For each step in finite volume restrict the covariance to the modes on which $\chi_h\ne0$. These are paired under $k\mapsto-k$ and avoid the sine zeros on the doubly antiperiodic grid. For the exponent of §2 the normalization in [GMT (2.15) and (6.36)](https://arxiv.org/pdf/1406.7710v4#page=52) is a Pfaffian ratio equal to one at $z=0$. Its square is
$$
 \det(I-M_hV)=\prod_{\gamma,k}(1+z\chi_h(k)).
$$
Modes with $\chi_h=0$ may be included with factor one. For $|z|<1/4$, $1+t z\chi_h(k)$ lies in the open right half-plane for $0\le t\le1$. For real $z$ the determinant criterion of (2.15) follows. For complex $z$ the normalized ratio is holomorphic and the unique square root continued from one, as is also seen by the finite Wick identity. Thus the **additive** term in the log pressure is
$$
 \frac{t_\Lambda^{(h)}}{LM}
 =\frac1{2LM}\sum_{\gamma=1}^4\sum_{k}
 \operatorname{Log}(1+z_h\chi_h(k)),\qquad \operatorname{Log}(1)=0 .
$$
The full grid is used with the Majorana factor $1/2$. This sums the logarithms of the individual factors along their branches and stays valid even if the determinant crosses the cut of a principal square root. Field rescalings after this change are pushforwards of normalized Gaussian expectations and generate no further scalar. The interaction logarithm of §2 accounts separately for $\widetilde E^{(h-1)}$ in (6.51).

Replace the normalized sum by $\int_k$ for the plane density. The logarithm has a smooth compactly supported representative in the principal square, with derivatives of each fixed order in $u=rk$ bounded by $C_N |z_h|$ by the uniform denominator bound. The Fourier coefficient at $x$ is at most $C_N |z_h|r^{-2}(1+|x|/r)^{-N}$. In particular the plane density is $O(|\lambda|r^{-2})$. The signed sampling error is a sum over $x=(jL,kM)$ with $(j,k)\ne(0,0)$ and signs $(-1)^{j+k}$. Taking $N>s+2$ gives the bound
$$
 C_s|\lambda|\,r^{-2}(r/L)^s,\qquad r\le C L.
$$
This includes the initial scales and is independent of the aspect ratio.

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
